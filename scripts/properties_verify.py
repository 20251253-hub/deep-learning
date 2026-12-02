"""Verify joins, decisions and an isolated numerical replay of the property stage."""
import hashlib
import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
PROPS = Path("experiment/properties")
DATA = Path("experiment/data")


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    source = pd.read_csv(ROOT / DATA / "library.csv")
    known = pd.read_csv(ROOT / DATA / "activity_known_structures.csv")
    assert set(source.id).isdisjoint(known.id) and set(source.smiles).isdisjoint(known.smiles)
    preds = pd.read_csv(ROOT / PROPS / "predictions.csv")
    decisions = pd.read_csv(ROOT / PROPS / "decisions.csv")
    for table in [preds, decisions, pd.read_csv(ROOT / PROPS / "admet_all.csv")]:
        assert table.id.tolist() == source.id.tolist()
        assert np.isfinite(table.select_dtypes("number").to_numpy()).all()
    assert ((preds.ro5_violations <= 1) & (preds.pred_logS >= -4)).equals(decisions.property_pass.astype(bool))
    assert preds[["hERG", "HIA_Hou", "CYP3A4_Veith"]].apply(lambda col: col.between(0,1).all()).all()
    meta = json.loads((ROOT / PROPS / "endpoints.json").read_text(encoding="utf-8"))
    assert meta["library_sha256"] == sha(ROOT / DATA / "library.csv")
    observed = pd.read_csv(ROOT / PROPS / "solubility_test.csv")
    assert np.isclose(meta["test_mae_log10_mol_l"], (observed.pred_logS - observed.observed_logS).abs().mean())
    with tempfile.TemporaryDirectory(prefix="w13-replay-") as tmp:
        replica = Path(tmp)
        for rel in [DATA/"library_sample.csv", DATA/"library_source.json", DATA/"activity_known_structures.csv",
                    PROPS/"delaney-processed.csv", Path("scripts/library_prepare.py"), Path("scripts/properties_predict.py")]:
            (replica/rel).parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(ROOT/rel, replica/rel)
        for script in ["library_prepare.py", "properties_predict.py"]:
            subprocess.run([sys.executable, str(replica/"scripts"/script)], cwd=replica, check=True)
        comparisons = {}
        for rel in [DATA/"library.csv", DATA/"library_audit.csv", PROPS/"predictions.csv",
                    PROPS/"decisions.csv", PROPS/"admet_all.csv", PROPS/"solubility_test.csv"]:
            expected, replay = pd.read_csv(ROOT/rel), pd.read_csv(replica/rel)
            pd.testing.assert_frame_equal(expected, replay, check_exact=False, rtol=1e-6, atol=1e-7)
            comparisons[rel.as_posix()] = {"reference_sha256": sha(ROOT/rel), "replay_sha256": sha(replica/rel),
                                           "rows": len(expected), "numeric_agreement": True}
    verification = {"mode":"fresh temporary directory; copied inputs and scripts only, local trained MLP and ADMET inference repeated",
                    "known_structure_overlap": 0, "ids_checked": len(source), "property_pass":int(decisions.property_pass.sum()),
                    "numeric_rtol":1e-6, "numeric_atol":1e-7, "tables":comparisons}
    (ROOT / PROPS / "verification.json").write_text(json.dumps(verification, indent=2) + "\n", encoding="utf-8")
    print(f"Verified {len(comparisons)} tables and {len(source)} candidate IDs.")


if __name__ == "__main__":
    main()
