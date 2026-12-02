"""Paired, scaffold-cluster bootstrap on the fixed held-out test predictions."""
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr


def measures(y, model, median):
    error = np.abs(y - model).mean()
    return error, spearmanr(y, model).statistic, error - np.abs(y - median).mean()


def main():
    out = Path("experiment/activity")
    source = out / "test_predictions.csv"
    frame = pd.read_csv(source)
    card = json.loads((out / "model_card.json").read_text(encoding="utf-8"))
    model_name = card["model_chosen_by_validation_MAE"]
    y = frame.observed_pIC50.to_numpy()
    model = frame[model_name + "_pIC50"].to_numpy()
    baseline = frame.median_pIC50.to_numpy()
    clusters = list(frame.groupby("scaffold",sort=True).indices.values())
    if sum(map(len,clusters)) != len(y):
        raise ValueError("Every held-out molecule must belong to a test scaffold")
    seed, draws = 20261203, 5000
    rng = np.random.default_rng(seed)
    values = np.empty((draws,3))
    for i in range(draws):
        sampled = rng.integers(len(clusters),size=len(clusters))
        indices = np.concatenate([clusters[j] for j in sampled])
        values[i] = measures(y[indices],model[indices],baseline[indices])
    names = ["MAE_pIC50", "Spearman_rho", "MAE_model_minus_train_median_pIC50"]
    estimate = measures(y,model,baseline)
    stats = pd.read_csv(out/"metrics.csv").set_index(["split","model"])
    np.testing.assert_allclose(estimate,[stats.loc[("test",model_name),"MAE"],
        stats.loc[("test",model_name),"spearman_rho"],
        stats.loc[("test",model_name),"MAE"]-stats.loc[("test","median"),"MAE"]])
    digest = hashlib.sha256(source.read_bytes()).hexdigest()
    rows = []
    for j,name in enumerate(names):
        samples = values[np.isfinite(values[:,j]),j]
        lo,hi = np.quantile(samples,[.025,.975],method="linear")
        rows.append(dict(metric=name,model=model_name,estimate=estimate[j],ci95_low=lo,ci95_high=hi,
                         test_molecules=len(y),test_scaffolds=len(clusters),bootstrap_draws=draws,
                         valid_draws=len(samples),seed=seed,cluster="test_Murcko_scaffold",
                         interval="paired percentile, molecule-weighted within bootstrap replicate",
                         predictions_sha256=digest))
    result=pd.DataFrame(rows)
    result.to_csv(out / "test_uncertainty.csv",index=False)
    print(result[["metric","estimate","ci95_low","ci95_high","test_scaffolds","valid_draws"]].to_string(index=False))


if __name__ == "__main__":
    main()
