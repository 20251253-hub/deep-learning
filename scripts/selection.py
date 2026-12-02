"""Apply the filed screening rules. Run 'pilot' before docking, then 'final'."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path


E = Path("experiment")
OUT = E / "selection"


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def by_id(path):
    records = rows(path)
    indexed = {r["id"]: r for r in records}
    if len(indexed) != len(records):
        raise ValueError(f"Duplicate IDs in {path}")
    return indexed


def write(path, records, columns):
    temp = path.with_suffix(".tmp")
    with temp.open("w", newline="", encoding="utf-8-sig") as stream:
        writer = csv.DictWriter(stream, fieldnames=columns, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(records)
    temp.replace(path)


def yes(value):
    return str(value).lower() in ("true", "1")


def join_predictions():
    library = by_id(E / "data/library.csv")
    props = by_id(E / "properties/decisions.csv")
    activity = by_id(E / "activity/library_predictions.csv")
    if not library.keys() == props.keys() == activity.keys():
        raise ValueError("Library, property and activity ID sets differ")
    known = rows(E / "data/activity_known_structures.csv")
    if (set(library) & {r["id"] for r in known} or
        {r["smiles"] for r in library.values()} & {r["smiles"] for r in known}):
        raise ValueError("Library contains a known target measurement")
    merged = []
    for cid, record in library.items():
        if not record["smiles"] == props[cid]["smiles"] == activity[cid]["smiles"]:
            raise ValueError(f"Parent structure differs for {cid}")
        data = {**record, **props[cid], **activity[cid]}
        if not all(math.isfinite(float(data[k])) for k in
                   ("pred_pIC50", "pred_logS", "hERG", "HIA_Hou", "train_max_tanimoto")):
            raise ValueError(f"Non-finite prediction for {cid}")
        merged.append(data)
    return merged


def diverse(records, used, size):
    chosen = []
    for row in records:
        if len(chosen) == size:
            break
        if row["scaffold"] not in used:
            used.add(row["scaffold"])
            chosen.append(row)
    return chosen


def choose_pilot(records, policy, validated):
    assert all(yes(r["test_activity_gate_pass"]) == validated for r in records)
    pool = [r for r in records if yes(r["property_pass"])]
    pool.sort(key=lambda r: (-float(r["pred_pIC50"]) if validated else 0, r["id"]))
    used = set()
    top = diverse(pool, used, policy["pilot"]["priority_slots"])
    ordered = sorted(pool, key=lambda r: hashlib.sha256(("IIH-pilot-v1:" + r["id"]).encode()).digest())
    explore = diverse(ordered, used, policy["pilot"]["exploration_slots"])
    choices = {r["id"]: "priority" for r in top}
    choices.update({r["id"]: "exploration" for r in explore})
    for r in records:
        r["pilot_group"] = choices.get(r["id"], "")
    return top + explore


def pilot():
    policy = json.loads((OUT / "rules.json").read_text(encoding="utf-8"))
    records = join_predictions()
    card = json.loads((E / "activity/model_card.json").read_text())
    chosen = choose_pilot(records, policy, card["test_activity_gate_pass"])
    write(OUT / "screening_audit.csv", records, list(records[0]))
    write(OUT / "pilot.csv", chosen, list(records[0]))
    print(f"Library {len(records)}, properties {sum(yes(r['property_pass']) for r in records)}, selected {len(chosen)}")


def final():
    verification = json.loads((E / "docking/verification.json").read_text(encoding="utf-8"))
    if verification["pilot_input_sha256"] != hashlib.sha256((OUT / "pilot.csv").read_bytes()).hexdigest():
        raise ValueError("GNINA verification belongs to different pilot input")
    pilot_rows = by_id(OUT / "pilot.csv")
    redock = rows(E / "docking/redock.csv")
    if (len(redock) != 1 or redock[0]["engine"].upper() != "GNINA"
            or not yes(redock[0]["pass"]) or not 0 <= float(redock[0]["top1_symmetry_rmsd_A"]) <= 2.0):
        raise ValueError("GNINA redocking gate not met")
    scores = by_id(E / "docking/scores.csv")
    if scores.keys() != pilot_rows.keys():
        raise ValueError("Incomplete GNINA score audit")
    measured = verification["engines"]["GNINA"]
    if measured["inputs"] != len(scores) or measured["successful"] != sum(r["status"]=="success" for r in scores.values()):
        raise ValueError("GNINA verification and scores disagree")
    eligible = []
    for cid, score in scores.items():
        if score["engine"].upper() != "GNINA" or score["status"] not in {"success","failed","failure"}:
            raise ValueError(f"Unexpected docking engine or status for {cid}")
        if score["status"] == "success":
            affinity, cnn = float(score["affinity"]), float(score["cnn_pose_score"])
            if not math.isfinite(affinity) or not 0 <= cnn <= 1 or not Path(score["pose_sdf"]).is_file():
                raise ValueError(f"Unusable successful pose for {cid}")
            if affinity < 0 and cnn >= 0.5:
                eligible.append({**pilot_rows[cid], **score})
    eligible.sort(key=lambda r: (-float(r["pred_pIC50"]) if yes(r["test_activity_gate_pass"]) else 0,
                                 -float(r["cnn_pose_score"]), float(r["affinity"]), r["id"]))
    finalists = diverse(eligible, set(), 3)
    header = list(dict.fromkeys([*next(iter(pilot_rows.values())), *next(iter(scores.values()))]))
    write(OUT / "finalists.csv", finalists, header)
    audit = rows(OUT / "screening_audit.csv")
    stages = [("Sample", len(rows(E / "data/library_sample.csv"))), ("Library", len(audit)),
              ("Ro5", sum(yes(r["ro5_pass"]) for r in audit)),
              ("Solubility and Ro5", sum(yes(r["property_pass"]) for r in audit)),
              ("Docking pilot", len(scores)), ("Successful GNINA", sum(r["status"]=="success" for r in scores.values())),
              ("Pose criteria",len(eligible)), ("Finalists",len(finalists))]
    write(OUT / "counts.csv", [dict(stage=s,n=n) for s,n in stages], ["stage","n"])
    print(stages)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=["pilot", "final"])
    (pilot if parser.parse_args().stage == "pilot" else final)()
