"""Offline report preflight. Print verified facts only after all required checks pass."""
import csv
import gzip
import hashlib
import json
import math
import sys
from collections import Counter
from pathlib import Path
from statistics import median

from selection import E, OUT, by_id, choose_pilot, join_predictions, rows, yes


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def stored(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def expansion():
    folder = E / "expansion"
    if not (folder / "summary.json").exists():
        return None
    stats = stored(folder / "summary.json")
    receipt = stored(folder / "verification.json")
    require(receipt["status"] == "passed" and
            receipt["summary_sha256"] == hashlib.sha256((folder/"summary.json").read_bytes()).hexdigest(),
            "Expansion verification receipt")
    for path, digest in stats["outputs_sha256"].items():
        require(hashlib.sha256((folder/path).read_bytes()).hexdigest()==digest, f"Expansion data: {path}")
    stats = {k:stats[k] for k in ["sampled_ids","valid_parents","cohort_scaffolds","new_scaffolds_vs_primary",
             "union_scaffolds","with_predictions","ro5_and_logS_pass","similarity_at_least_0_30_and_property_pass"]}
    proposed = by_id(folder / "proposed_batch.csv")
    result = {"prescreen":stats,"proposed":len(proposed),"primary_finalists_unchanged":True}
    scorefile = folder / "docking/scores.csv"
    scores = by_id(scorefile) if scorefile.exists() else {}
    require(scores.keys() <= proposed.keys(), "Supplemental docking ID mismatch")
    for cid,r in scores.items():
        require(r["engine"].upper()=="GNINA" and r["status"] in {"success","failed","failure"}, f"Supplemental row: {cid}")
        if r["status"]=="success":
            require(hashlib.sha256(Path(r["pose_sdf"]).read_bytes()).hexdigest()==r["pose_sha256"],f"Supplemental pose: {cid}")
    result.update(docking_complete=scores.keys()==proposed.keys(),returned=len(scores),
                  successful=sum(r["status"]=="success" for r in scores.values()))
    if result["docking_complete"]:
        verified = stored(folder / "docking/verification.json")
        require(verified["pilot_input_sha256"] == hashlib.sha256((folder/"proposed_batch.csv").read_bytes()).hexdigest()
                and verified["engines"]["GNINA"]["successful"] == result["successful"], "Supplemental docking audit")
        result["by_arm"] = {}
        for arm in sorted({r["arm"] for r in proposed.values()}):
            arm_rows = [scores[cid] for cid in scores if proposed[cid]["arm"]==arm]
            passed = [r["id"] for r in arm_rows if r["status"]=="success"
                      and float(r["affinity"])<0 and float(r["cnn_pose_score"])>=0.5]
            result["by_arm"][arm] = {"screened":len(arm_rows),"successful":sum(r["status"]=="success" for r in arm_rows),
                                     "pass_same_pose_criteria":len(passed),"passing_ids":passed}
    return result


def verify():
    comparison = rows(E / "target_review/comparison.csv")
    require({r["target_id"] for r in comparison} == {"CHEMBL4235", "CHEMBL1827"} and len(comparison)==2,
            "target_review/comparison.csv: expected two distinct target comparisons")
    with (E / "target_review/sources.tsv").open(encoding="utf-8-sig", newline="") as f:
        targets = list(csv.DictReader(f, delimiter="\t"))
    require({r["target_id"] for r in targets} == {r["target_id"] for r in comparison}, "Missing target source")
    for r in targets:
        path = E / "target_review" / r["snapshot"]
        require(hashlib.sha256(path.read_bytes()).hexdigest() == r["sha256"], f"Target snapshot: {path}")
    activity = stored(E / "activity/verification.json")
    for path, digest in activity["sha256"].items():
        require(hashlib.sha256(Path(path).read_bytes()).hexdigest() == digest, f"Activity checksum: {path}")
    library, props = by_id(E / "data/library.csv"), by_id(E / "properties/decisions.csv")
    activity_archive = E / "data/activity_source/activity.json.gz"
    with gzip.open(activity_archive, "rt", encoding="utf-8") as stream:
        measured_ids = {r["molecule_chembl_id"] for r in json.load(stream)}
    require(library.keys().isdisjoint(measured_ids), "Measured ID in primary sample")
    if (E / "expansion/library.csv").is_file():
        require(by_id(E / "expansion/library.csv").keys().isdisjoint(measured_ids),
                "Measured ID in supplementary sample")
    predictions, audit = by_id(E / "activity/library_predictions.csv"), by_id(OUT / "screening_audit.csv")
    require(library.keys() == props.keys() == predictions.keys() == audit.keys(), "Library ID mismatch")
    original = join_predictions()
    pilot = by_id(OUT / "pilot.csv")
    require(set(pilot) == {cid for cid,r in audit.items() if r["pilot_group"]}, "Pilot ID mismatch")
    require(all(yes(props[cid]["property_pass"]) for cid in pilot), "Ineligible pilot member")
    require(len({r["scaffold"] for r in pilot.values()}) == len(pilot), "Repeated pilot scaffold")
    policy = stored(OUT / "rules.json")
    require(policy["version"] == 1, "Review screening rules version")
    validated = stored(E / "activity/model_card.json")["test_activity_gate_pass"]
    expected = choose_pilot(original, policy, validated)
    require(original == list(audit.values()), "Audit differs from source predictions")
    require(expected == list(pilot.values()), "Pilot differs from filed rules or values")
    redock = rows(E / "docking/redock.csv")
    require(len(redock)==1 and redock[0]["engine"].upper()=="GNINA" and yes(redock[0]["pass"]) and
            0 <= float(redock[0]["top1_symmetry_rmsd_A"]) <= 2, "GNINA redock gate")
    scores = by_id(E / "docking/scores.csv")
    require(scores.keys() == pilot.keys(),
            f"experiment/docking/scores.csv: {len(scores.keys() & pilot.keys())}/{len(pilot)} pilot IDs, "
            f"{len(scores.keys() - pilot.keys())} unexpected IDs")
    eligible = []
    for cid, record in scores.items():
        require(record["engine"].upper()=="GNINA" and record["status"] in {"success","failed","failure"},
                f"Unknown docking engine/status: {cid}")
        if record["status"] != "success":
            continue
        aff, cnn = float(record["affinity"]), float(record["cnn_pose_score"])
        require(math.isfinite(aff) and 0 <= cnn <= 1 and Path(record["pose_sdf"]).is_file(),
                f"Pose file or score: {cid}")
        require(hashlib.sha256(Path(record["pose_sdf"]).read_bytes()).hexdigest() == record["pose_sha256"],
                f"Candidate pose checksum: {cid}")
        if aff < 0 and cnn >= .5:
            eligible.append(cid)
    eligible.sort(key=lambda cid: (-float(predictions[cid]["pred_pIC50"]) if validated else 0,
                                   -float(scores[cid]["cnn_pose_score"]), float(scores[cid]["affinity"]), cid))
    final = rows(OUT / "finalists.csv")
    require([r["id"] for r in final] == eligible[:3], "Finalists do not match preregistered ordering")
    structures = rows(OUT / "structure_features.csv")
    require([(r["id"],r["smiles"],r["scaffold"]) for r in structures] ==
            [(r["id"],r["smiles"],r["scaffold"]) for r in final], "Structure panel input mismatch")
    for r in final:
        cid=r["id"]
        require(all(r[k] == scores[cid][k] for k in ["affinity","cnn_pose_score","pose_sdf"]) and
                all(r[k] == audit[cid][k] for k in ["smiles","scaffold","pred_pIC50","pred_logS","hERG","HIA_Hou"]),
                f"Finalist source mismatch: {cid}")
    count = {"Sample":len(rows(E/"data/library_sample.csv")), "Library":len(library),
             "Ro5":sum(yes(r["ro5_pass"]) for r in props.values()),
             "Solubility and Ro5":sum(yes(r["property_pass"]) for r in props.values()),
             "Docking pilot":len(pilot),"Successful GNINA":sum(r["status"]=="success" for r in scores.values()),
             "Pose criteria":len(eligible),"Finalists":len(final)}
    saved = rows(OUT / "counts.csv")
    require([(r["stage"],int(r["n"])) for r in saved] == list(count.items()), "Stage count mismatch")
    index = stored(E / "figures/index.json")
    require(bool(index), "Empty figure index")
    expected_figures = {"activity_validation.png", "properties.png", "selection_counts.png"}
    if final:
        expected_figures.add("finalist_structures.png")
    if any(r["status"] == "success" for r in scores.values()):
        expected_figures.add("activity_docking.png")
    require(expected_figures.issubset({Path(entry["file"]).name for entry in index}), "Missing final figure")
    for entry in index:
        for path, digest in {**entry["source_sha256"],entry["file"]:entry["figure_sha256"]}.items():
            require(hashlib.sha256(Path(path).read_bytes()).hexdigest() == digest, f"Figure source or image: {path}")
    test = rows(E / "activity/test_predictions.csv")
    contacts = rows(E / "docking/top_pose_contacts.csv")
    nearest_contacts = {r["id"]:sorted((c for c in contacts if c["id"]==r["id"]),
                        key=lambda c:float(c["min_heavy_distance_A"]))[:2] for r in final}
    return {"target_comparison":comparison, "clinical_evidence":rows(E / "target_review/clinical_evidence.csv"),
            "counts":count, "finalists":final, "structure_features":structures,
            "top_pose_geometric_contacts":nearest_contacts,
            "model_metrics":rows(E/"activity/metrics.csv"), "domain_low":activity["low_similarity_count"],
            "domain_pilot_low":sum(yes(r["low_similarity_flag"]) for r in pilot.values()),
            "domain_test_low":sum(yes(r["low_similarity_flag"]) for r in test),
            "train_similarity_test_median":median(float(r["train_max_tanimoto"]) for r in test),
            "train_similarity_library_median":median(float(r["train_max_tanimoto"]) for r in predictions.values()),
            "gnina_redock":redock, "docking_status":dict(Counter(r["status"] for r in scores.values())),
            "docking_verification":stored(E / "docking/verification.json"),
            "docking_exclusions":[{"id":cid, "status":r["status"], "affinity":r["affinity"],
                "cnn_pose_score":r["cnn_pose_score"], "error":r.get("error","")} for cid,r in scores.items()
                if cid not in eligible],
            "redock_first_attempt":rows(E / "docking/redock_attempts/dry/redock.csv"),
            "model_uncertainty":rows(E / "activity/test_uncertainty.csv"),
            "admet_sensitivity":rows(E / "properties/admet_sensitivity.csv"),
            "solubility_admet":stored(E / "properties/endpoints.json"),
            "curation":stored(E / "data/activity_counts.json"),
            "figures":index,"supplementary_chEMBL_cohort":expansion()}


if __name__ == "__main__":
    try:
        print(json.dumps(verify(),ensure_ascii=False,indent=2))
    except (OSError,ValueError,KeyError,csv.Error) as exc:
        print(f"Incomplete or inconsistent report evidence: {exc}", file=sys.stderr)
        sys.exit(1)
