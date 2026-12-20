"""Summarise the docking of the generated structures against the finalists.

The generated molecules went through the same receptor, the same pocket water
and the same GNINA settings as the screen's own candidates, so the two sets of
numbers can sit side by side. This writes the counts and the comparison into
one file, because the report quotes counts from a summary rather than counting
rows itself.

Run from the repository root:

    .work/library-env/Scripts/python scripts/reinvent_dock_summary.py
"""
import csv
import json
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
E = ROOT / "experiment"
RUN = E / "reinvent" / "docking"


def rows(path):
    with Path(path).open(encoding="utf-8-sig") as handle:
        return list(csv.DictReader(handle))


def contacts_by_id(path):
    found = defaultdict(list)
    for row in rows(path):
        found[row["id"]].append(row)
    return found


def main():
    scored = rows(RUN / "scores.csv")
    redock = rows(RUN / "redock.csv")[0]
    proposed = json.loads((E / "reinvent" / "proposed_rules.json")
                          .read_text(encoding="utf-8"))
    predicted = {record["id"]: record for record in proposed["chosen"]}

    generated = contacts_by_id(RUN / "top_pose_contacts.csv")
    crystal = contacts_by_id(E / "docking" / "top_pose_contacts.csv")
    reference = {row["residue"] + row["residue_number"]
                 for row in crystal["NN1_crystal"]}

    finalists = {row["id"] for row in rows(E / "selection" / "finalists.csv")}
    finalist_docking = {row["id"]: row for row in rows(E / "docking" / "scores.csv")
                        if row["id"] in finalists}

    records, passed = [], []
    for row in scored:
        affinity = float(row["affinity"])
        pose = float(row["cnn_pose_score"])
        gate = row["status"] == "success" and affinity < 0 and pose >= 0.5
        if gate:
            passed.append(row["id"])
        touching = generated[row["id"]]
        shared = [c for c in touching
                  if c["residue"] + c["residue_number"] in reference]
        records.append({
            "id": row["id"],
            "status": row["status"],
            "affinity_kcal_mol": round(affinity, 4),
            "cnn_pose_score": round(pose, 4),
            "cnn_affinity": round(float(row["cnn_affinity"]), 4),
            "elapsed_s": round(float(row["elapsed_s"]), 3),
            "pose_criteria_pass": gate,
            "contacts": len(touching),
            "contacts_shared_with_NN1_crystal": len(shared),
            "pred_pIC50": predicted[row["id"]]["pred_pIC50"],
            "pred_logS": predicted[row["id"]]["pred_logS"],
            "tanimoto_to_seed": predicted[row["id"]]["tanimoto_to_input"],
            "seed_smiles": predicted[row["id"]]["input_smiles"],
        })

    summary = {
        "docked": len(scored),
        "docking_success": sum(1 for r in scored if r["status"] == "success"),
        "pose_criteria_pass": len(passed),
        "elapsed_total_s": round(sum(float(r["elapsed_s"]) for r in scored), 3),
        "redock_rmsd_A": float(redock["top1_symmetry_rmsd_A"]),
        "redock_matches_primary": float(redock["top1_symmetry_rmsd_A"]) == 1.2489,
        "selection_rule": proposed["rule"],
        "eligible_before_selection": proposed["eligible"],
        "generated": records,
        "finalists_same_protocol": {
            cid: {"affinity_kcal_mol": round(float(row["affinity"]), 4),
                  "cnn_pose_score": round(float(row["cnn_pose_score"]), 4)}
            for cid, row in sorted(finalist_docking.items())},
        "note": ("Same receptor, same pocket water HOH A1010 and the same GNINA "
                 "settings as the screen's own docking; the protocol file in "
                 "this run directory has to equal the validated one or the run "
                 "refuses to start. Affinities and pose scores are model "
                 "output, not measurements."),
    }
    path = E / "reinvent" / "docking_summary.json"
    path.write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n",
                    encoding="utf-8")

    print(f"docked {summary['docked']}, pose gate {summary['pose_criteria_pass']}, "
          f"redock RMSD {summary['redock_rmsd_A']}")
    for record in records:
        print(f"  {record['id']}  {record['affinity_kcal_mol']:8.4f}  "
              f"shared contacts {record['contacts_shared_with_NN1_crystal']}"
              f"/{record['contacts']}")


if __name__ == "__main__":
    main()
