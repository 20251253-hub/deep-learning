"""Fit and evaluate HSD11B1 pIC50 models or score a library using frozen weights."""
import argparse
import hashlib
import json
import platform
import tempfile
from importlib.metadata import version
from pathlib import Path

import joblib
import lightning.pytorch as pl
import numpy as np
import pandas as pd
import torch
from chemprop import data, models, nn
from lightning.pytorch.callbacks import EarlyStopping, ModelCheckpoint
from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator
from scipy.stats import spearmanr
from sklearn.ensemble import RandomForestRegressor
from sklearn.metrics import mean_absolute_error, mean_squared_error

DATA = Path("experiment/data")
OUT = Path("experiment/activity")
SEED = 13
GEN = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
MODEL_NAMES = ("rf", "dmpnn")


def fingerprints(smiles):
    return [GEN.GetFingerprint(Chem.MolFromSmiles(s)) for s in smiles]


def features(fps):
    return np.array([fp.ToList() for fp in fps], dtype=np.uint8)


def graph_dataset(frame, training=False):
    targets = frame.pIC50 if training else np.full(len(frame), np.nan)
    ds = data.MoleculeDataset([
        data.MoleculeDatapoint.from_smi(s, y=np.array([y], dtype=float))
        for s,y in zip(frame.smiles, targets, strict=True)
    ])
    ds.cache = True
    return ds


def graph_train(train, val):
    training, validation = graph_dataset(train, True), graph_dataset(val, True)
    scaler = training.normalize_targets()
    validation.normalize_targets(scaler)
    block = nn.BondMessagePassing(d_h=128, depth=3, dropout=.10)
    predictor = nn.RegressionFFN(input_dim=128, hidden_dim=128, n_layers=1, dropout=.10,
                                 output_transform=nn.UnscaleTransform.from_standard_scaler(scaler))
    model = models.MPNN(block, nn.MeanAggregation(), predictor, metrics=[nn.MAE()])
    train_loader = data.build_dataloader(training, batch_size=48, shuffle=True, seed=SEED,
                                         drop_last=False, num_workers=0)
    val_loader = data.build_dataloader(validation, batch_size=48, shuffle=False, drop_last=False, num_workers=0)
    with tempfile.TemporaryDirectory() as tmp:
        checkpoint = ModelCheckpoint(tmp, filename="best", monitor="val/mae", mode="min", save_top_k=1)
        early = EarlyStopping(monitor="val/mae", patience=8, mode="min")
        logger = pl.loggers.CSVLogger(str(OUT), name="training", version="dmpnn")
        trainer = pl.Trainer(accelerator="cpu", devices=1, max_epochs=40, deterministic=True,
                             logger=logger, callbacks=[checkpoint, early], enable_model_summary=False,
                             enable_progress_bar=False, log_every_n_steps=8)
        trainer.fit(model, train_loader, val_loader)
        state = torch.load(checkpoint.best_model_path, map_location="cpu", weights_only=False)
        model.load_state_dict(state["state_dict"])
        models.save_model(OUT / "dmpnn.pt", model, output_columns=["pIC50"])
        return int(state["epoch"]) + 1


def graph_predict(model, frame):
    loader = data.build_dataloader(graph_dataset(frame), batch_size=64, shuffle=False,
                                   drop_last=False, num_workers=0)
    model.eval()
    with torch.inference_mode():
        return torch.cat([model.predict_step(batch, i) for i,batch in enumerate(loader)]).flatten().numpy()


def dataset():
    clean = pd.read_csv(DATA / "activity_clean.csv")
    splits = pd.read_csv(DATA / "splits.csv")
    frame = clean.merge(splits, on=["id", "scaffold"], validate="1:1")
    assert len(frame) == len(clean) == len(splits)
    assert frame.groupby("scaffold").split.nunique().max() == 1
    return {name: part.reset_index(drop=True) for name,part in frame.groupby("split")}


def score(frame, learners, median, train_fps, training_ids):
    fps = fingerprints(frame.smiles)
    out = frame[["id", "smiles"]].copy()
    out["median_pIC50"] = median
    # Fixed tree summation order makes the saved inference CSV byte-reproducible.
    learners["rf"].n_jobs = 1
    out["rf_pIC50"] = learners["rf"].predict(features(fps))
    out["dmpnn_pIC50"] = graph_predict(learners["dmpnn"], frame)
    nearest = [DataStructs.BulkTanimotoSimilarity(fp, train_fps) for fp in fps]
    out["train_max_tanimoto"] = [max(sims) for sims in nearest]
    out["nearest_train_id"] = [training_ids[int(np.argmax(sims))] for sims in nearest]
    out["low_similarity_flag"] = out.train_max_tanimoto < .30
    return out


def train_models():
    from time import perf_counter
    OUT.mkdir(parents=True, exist_ok=True)
    pl.seed_everything(SEED, workers=True)
    parts = dataset()
    train = parts["train"]
    train_fps = fingerprints(train.smiles)
    tic = perf_counter()
    rf = RandomForestRegressor(n_estimators=256, min_samples_leaf=2, max_features=.5,
                               random_state=SEED, n_jobs=3)
    rf.fit(features(train_fps), train.pIC50)
    joblib.dump(rf, OUT / "rf.joblib", compress=3)
    rf_seconds = perf_counter() - tic
    tic = perf_counter()
    best_epoch = graph_train(train, parts["val"])
    dmpnn_seconds = perf_counter() - tic
    learners = {"rf":rf, "dmpnn":models.load_model(OUT / "dmpnn.pt")}
    median = float(train.pIC50.median())
    metric_rows = []
    selected = None
    passed = False
    for split in ("val","test"):
        part = parts[split]
        pred = score(part, learners, median, train_fps, train.id.to_list())
        pred["observed_pIC50"] = part.pIC50
        pred["scaffold"] = part.scaffold
        pred.to_csv(OUT / (split + "_predictions.csv"), index=False)
        stats = {}
        for name in ("median", *MODEL_NAMES):
            x = pred[name + "_pIC50"]
            rho = float(spearmanr(part.pIC50, x).statistic) if x.nunique()>1 else None
            stats[name] = {"split":split, "model":name, "n":len(x),
                           "MAE":mean_absolute_error(part.pIC50, x),
                           "RMSE":mean_squared_error(part.pIC50, x)**.5, "spearman_rho":rho}
            metric_rows.append(stats[name])
        if split=="val":
            selected = min(MODEL_NAMES, key=lambda name:stats[name]["MAE"])
        else:
            passed = stats[selected]["MAE"] < stats["median"]["MAE"] and (stats[selected]["spearman_rho"] or 0) > 0
    pd.DataFrame(metric_rows).to_csv(OUT / "metrics.csv",index=False)
    meta = {"target":"CHEMBL4235", "endpoint":"pIC50 = 9 - log10(IC50 in nM)",
            "model_chosen_by_validation_MAE":selected, "test_activity_gate_pass":bool(passed),
            "gate":"frozen model test MAE < train-median test MAE and test Spearman rho > 0",
            "median_train":median, "max_epochs":40, "best_epoch_one_based":best_epoch,
            "seed":SEED, "train_seconds":{"rf":rf_seconds,"dmpnn":dmpnn_seconds},
            "device":"cpu", "python":platform.python_version(),
            "package_versions":{p:version(p) for p in ["torch","lightning","chemprop","numpy","scikit-learn","rdkit","scipy","pandas"]},
            "sha256":{p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in
                      [DATA/"activity_clean.csv", DATA/"splits.csv", OUT/"rf.joblib", OUT/"dmpnn.pt"]}}
    (OUT/"model_card.json").write_text(json.dumps(meta,indent=2), encoding="utf-8")
    print(pd.DataFrame(metric_rows).to_string(index=False))
    print(selected, passed)


def score_library(library_path):
    m = json.loads((OUT/"model_card.json").read_text())
    for p in [DATA/"activity_clean.csv", DATA/"splits.csv", OUT/"rf.joblib", OUT/"dmpnn.pt"]:
        assert hashlib.sha256(p.read_bytes()).hexdigest() == m["sha256"][p.name], "Retraining required: "+p.name
    frame = pd.read_csv(library_path)
    known = pd.read_csv(DATA / "activity_known_structures.csv")
    assert frame.id.is_unique and frame.smiles.is_unique
    assert set(frame.id).isdisjoint(known.id) and set(frame.smiles).isdisjoint(known.smiles)
    train = dataset()["train"]
    learners = {"rf":joblib.load(OUT/"rf.joblib"),"dmpnn":models.load_model(OUT/"dmpnn.pt")}
    pred = score(frame,learners,m["median_train"],fingerprints(train.smiles),train.id.to_list())
    pred["selected_model"] = m["model_chosen_by_validation_MAE"]
    pred["pred_pIC50"] = pred[m["model_chosen_by_validation_MAE"] + "_pIC50"]
    pred["test_activity_gate_pass"] = m["test_activity_gate_pass"]
    pred.to_csv(OUT / "library_predictions.csv", index=False)
    print(f"Scored {len(pred)} rows. Low reference similarity: {pred.low_similarity_flag.sum()}.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["train","predict"])
    parser.add_argument("--library", type=Path, default=DATA / "library.csv")
    args = parser.parse_args()
    torch.set_num_threads(4)
    if args.action == "train":
        train_models()
    else:
        score_library(args.library)
