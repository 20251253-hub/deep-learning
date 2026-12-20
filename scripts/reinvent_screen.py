"""Score the structures REINVENT4 generated from the three finalists.

The brief's fifth item: a generative model takes the structures the virtual
screen selected and makes varied ones from them, to reach chemical space the
fixed ChEMBL sample does not hold. Sampling happens in its own environment,
because REINVENT4 pins torch 2.13 and the screening models want 2.15; this
script reads the SMILES that run wrote and puts them through the very models
the rest of the project used, so the numbers mean the same thing.

Run from the repository root with the library environment:

    .work/library-env/Scripts/python scripts/reinvent_screen.py \
        --sampling .work/reinvent-run/sampling.csv
"""
import argparse
import hashlib
import json
import sys
from collections import Counter
from pathlib import Path

import joblib
import numpy as np
import pandas as pd
from chemprop import models
from rdkit import Chem, RDLogger
from rdkit.Chem.Scaffolds import MurckoScaffold

sys.path.insert(0, str(Path(__file__).resolve().parent))

import activity_model
import properties_predict
from library_prepare import canonical_parent

ROOT = Path(__file__).resolve().parents[1]
E = ROOT / "experiment"
OUT = E / "reinvent"
LOGS_FLOOR = -4.0

RDLogger.DisableLog("rdApp.*")


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def seeds():
    """The three finalists, read from the selection they came out of."""
    frame = pd.read_csv(E / "selection" / "finalists.csv")
    return frame[["id", "smiles", "scaffold"]]


def known_structures():
    """Compounds already measured against the target, and the fixed library."""
    known = pd.read_csv(E / "data" / "activity_known_structures.csv")
    library = pd.read_csv(E / "data" / "library.csv")
    return set(known.smiles), set(library.smiles), set(library.id)


def primary_scaffolds():
    """The scaffolds the fixed 512-compound sample already covers."""
    audit = pd.read_csv(E / "data" / "library_audit.csv")
    column = "scaffold" if "scaffold" in audit.columns else audit.columns[-1]
    return {s for s in audit[column].dropna() if s}


def standardise(generated, seed_smiles, known_smiles, library_smiles):
    """One row per sampled SMILES, saying what became of it."""
    rows = []
    seen = set()
    for record in generated.itertuples(index=False):
        row = {"input_smiles": record.Input_SMILES, "raw_smiles": record.SMILES,
               "tanimoto_to_input": float(record.Tanimoto),
               "nll": float(record.NLL), "smiles": "", "scaffold": "",
               "status": "included"}
        try:
            mol = canonical_parent(record.SMILES)
            parent = Chem.MolToSmiles(mol)
        except Exception:
            mol, parent = None, ""
        if mol is None or not parent:
            row["status"] = "invalid"
        elif parent in seed_smiles:
            row["status"] = "same as a finalist"
        elif parent in known_smiles:
            row["status"] = "already measured against the target"
        elif parent in library_smiles:
            row["status"] = "already in the fixed library"
        elif parent in seen:
            row["status"] = "duplicate"
        else:
            seen.add(parent)
            row["smiles"] = parent
            row["scaffold"] = MurckoScaffold.MurckoScaffoldSmiles(mol=mol) or "(acyclic)"
        rows.append(row)
    return pd.DataFrame(rows)


def properties(frame):
    """Ro5, predicted solubility and the ADMET flags, as the screen computed them."""
    model, meta = properties_predict.train_solubility()
    mols = [Chem.MolFromSmiles(s) for s in frame.smiles]
    desc = np.array([properties_predict.descriptors(mol) for mol in mols])
    out = pd.DataFrame(desc, columns=["MW", "cLogP", "HBD", "HBA", "TPSA",
                                      "rotatable_bonds"])
    out["ro5_violations"] = ((out.MW > 500).astype(int) + (out.cLogP > 5).astype(int)
                             + (out.HBD > 5).astype(int) + (out.HBA > 10).astype(int))
    out["pred_logS"] = model.predict(desc)
    out["ro5_pass"] = out.ro5_violations <= 1
    out["logS_pass"] = out.pred_logS >= LOGS_FLOOR
    out["property_pass"] = out.ro5_pass & out.logS_pass

    admet, device = properties_predict.predict_admet(list(frame.smiles))
    for endpoint in properties_predict.ENDPOINTS:
        out[endpoint] = admet[endpoint].to_numpy()
    out["low_absorption_flag"] = out.HIA_Hou < 0.5
    out["herg_risk_flag"] = out.hERG >= 0.5
    out["cyp3a4_inhibition_flag"] = out.CYP3A4_Veith >= 0.5
    return out.reset_index(drop=True), meta, str(device)


def activity(frame):
    """pIC50 from the same forest and message-passing network, unchanged."""
    card = json.loads((E / "activity" / "model_card.json").read_text(encoding="utf-8"))
    for name in ("rf.joblib", "dmpnn.pt"):
        path = E / "activity" / name
        assert digest(path) == card["sha256"][name], f"{name} is not the trained model"
    train = activity_model.dataset()["train"]
    learners = {"rf": joblib.load(E / "activity" / "rf.joblib"),
                "dmpnn": models.load_model(E / "activity" / "dmpnn.pt")}
    scored = activity_model.score(frame[["id", "smiles"]], learners,
                                  card["median_train"],
                                  activity_model.fingerprints(train.smiles),
                                  train.id.to_list())
    scored["selected_model"] = card["model_chosen_by_validation_MAE"]
    scored["pred_pIC50"] = scored[card["model_chosen_by_validation_MAE"] + "_pIC50"]
    return scored.reset_index(drop=True), card


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sampling", type=Path,
                        default=ROOT / ".work/reinvent-run/sampling.csv")
    parser.add_argument("--config", type=Path,
                        default=ROOT / ".work/reinvent-run/sampling.toml")
    parser.add_argument("--prior", type=Path,
                        default=ROOT / ".work/reinvent4/priors/mol2mol_similarity.prior")
    args = parser.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)

    seed_frame = seeds()
    known_smiles, library_smiles, _ = known_structures()
    generated = pd.read_csv(args.sampling)
    audit = standardise(generated, set(seed_frame.smiles), known_smiles, library_smiles)
    audit.to_csv(OUT / "generated.csv", index=False)

    kept = audit[audit.status == "included"].reset_index(drop=True)
    # Underscore, not hyphen: docking_gnina.py puts the identifier straight
    # into a file name and rejects anything but letters, digits and underscore.
    kept.insert(0, "id", [f"REINVENT_{i + 1:04d}" for i in range(len(kept))])

    covered = primary_scaffolds()
    kept["novel_scaffold"] = [s not in covered for s in kept.scaffold]

    prop, solubility_meta, admet_device = properties(kept)
    act, card = activity(kept)
    scored = pd.concat([kept.drop(columns=["raw_smiles", "status"]),
                        prop, act.drop(columns=["id", "smiles"])], axis=1)
    scored.to_csv(OUT / "scored.csv", index=False)

    passing = scored[scored.property_pass]
    counts = Counter(audit.status)
    summary = {
        "sampled": int(len(audit)),
        "status_counts": {k: int(v) for k, v in sorted(counts.items())},
        "valid_and_new": int(len(kept)),
        "unique_scaffolds": int(kept.scaffold.nunique()),
        "novel_scaffolds": int(kept.loc[kept.novel_scaffold, "scaffold"].nunique()),
        "novel_scaffold_compounds": int(kept.novel_scaffold.sum()),
        "ro5_pass": int(scored.ro5_pass.sum()),
        "property_pass": int(len(passing)),
        "property_pass_and_novel_scaffold":
            int((scored.property_pass & scored.novel_scaffold).sum()),
        "herg_flag": int(scored.herg_risk_flag.sum()),
        "low_absorption_flag": int(scored.low_absorption_flag.sum()),
        "median_tanimoto_to_seed": float(kept.tanimoto_to_input.median()),
        "median_train_similarity": float(scored.train_max_tanimoto.median()),
        "low_similarity_flag": int(scored.low_similarity_flag.sum()),
        "pred_pIC50_median": float(scored.pred_pIC50.median()),
        "pred_pIC50_max": float(scored.pred_pIC50.max()),
        "finalist_pred_pIC50": {
            row.id: float(row.rf_pIC50)
            for row in pd.read_csv(E / "selection" / "finalists.csv").itertuples()},
        "solubility_model": solubility_meta,
        "admet_device": admet_device,
        "activity_model_card_sha256": digest(E / "activity" / "model_card.json"),
    }
    (OUT / "summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    rules = {
        "generator": "REINVENT4 Mol2Mol sampling",
        "version": "v4.9",
        "prior": args.prior.name,
        "prior_sha256": digest(args.prior) if args.prior.exists() else None,
        "config_sha256": digest(args.config) if args.config.exists() else None,
        "seed_structures": seed_frame.to_dict("records"),
        "device": "cpu",
        "note": ("Sampling ran in a separate environment because REINVENT4 pins "
                 "torch 2.13 while the screening models use 2.15. Scoring here "
                 "uses the project's own trained models without retraining them."),
    }
    (OUT / "rules.json").write_text(
        json.dumps(rules, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    print(f"sampled {summary['sampled']}, kept {summary['valid_and_new']}, "
          f"novel scaffolds {summary['novel_scaffolds']}, "
          f"property pass {summary['property_pass']}")


if __name__ == "__main__":
    main()
