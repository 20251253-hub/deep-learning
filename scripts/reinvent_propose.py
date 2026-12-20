"""Pick the generated structures worth docking, and say how they were picked.

Docking costs about five minutes a ligand on this machine, so the generated
set is far too large to dock whole. Three go to GNINA. The rule is the one the
screen itself used, applied to the generated set: a structure has to clear the
property gate and sit on a scaffold the fixed sample never held, and among
those the highest predicted pIC50 go first. Ties break on the identifier, so
the choice does not depend on row order.

This selection is made after the predictions, not before them, and the report
says so. It is a shortlist for a pocket check, not a held-out test.

Run from the repository root with any environment that has pandas:

    .work/library-env/Scripts/python scripts/reinvent_propose.py
"""
import argparse
import json
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "experiment" / "reinvent"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--count", type=int, default=3)
    args = parser.parse_args()

    scored = pd.read_csv(OUT / "scored.csv")
    eligible = scored[scored.property_pass & scored.novel_scaffold]
    ranked = eligible.sort_values(["pred_pIC50", "id"], ascending=[False, True])
    chosen = ranked.head(args.count)

    batch = chosen[["id", "smiles"]].copy()
    batch.to_csv(OUT / "proposed_batch.csv", index=False)

    rules = {
        "rule": ("property_pass and novel_scaffold, then pred_pIC50 descending, "
                 "ties broken on id ascending"),
        "selected_after_prediction": True,
        "note": ("GNINA takes minutes a ligand on four CPU cores, so only the "
                 "top of the generated set is docked. This is a shortlist for "
                 "a pocket check, not a held-out test."),
        "eligible": int(len(eligible)),
        "docked": int(len(chosen)),
        "chosen": [{"id": r.id, "smiles": r.smiles,
                    "pred_pIC50": round(float(r.pred_pIC50), 4),
                    "pred_logS": round(float(r.pred_logS), 4),
                    "scaffold": r.scaffold,
                    "tanimoto_to_input": round(float(r.tanimoto_to_input), 4),
                    "train_max_tanimoto": round(float(r.train_max_tanimoto), 4),
                    "input_smiles": r.input_smiles}
                   for r in chosen.itertuples()],
    }
    (OUT / "proposed_rules.json").write_text(
        json.dumps(rules, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    print(f"{len(eligible)} eligible, {len(chosen)} proposed")
    for record in rules["chosen"]:
        print(f"  {record['id']}  pIC50 {record['pred_pIC50']}  "
              f"from {record['input_smiles'][:28]}")


if __name__ == "__main__":
    main()
