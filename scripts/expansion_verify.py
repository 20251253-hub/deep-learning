"""Offline integrity and selection check for the independent hash-rank expansion."""
import csv
import hashlib
import json
import math
from pathlib import Path

E = Path(__file__).resolve().parents[1] / "experiment"
OUT = E / "expansion"


def table(path):
    with path.open(encoding="utf-8-sig",newline="") as f:
        rows = list(csv.DictReader(f))
    result = {r["id"]: r for r in rows}
    if len(rows)!=len(result):
        raise ValueError("Nonunique IDs: "+str(path))
    return result


def check(condition,message):
    if not condition:
        raise ValueError(message)


def main():
    summary = json.loads((OUT/"summary.json").read_text(encoding="utf-8"))
    rules = json.loads((OUT/"rules.json").read_text(encoding="utf-8"))
    def checksum(path):
        return hashlib.sha256(path.read_bytes()).hexdigest()
    check(checksum(OUT/"rules.json")==summary["rules_sha256"], "Rules changed")
    check(checksum(OUT/"library_sample.csv")==summary["sample_sha256"], "Source changed")
    for name,expected in summary["outputs_sha256"].items():
        check(checksum(OUT/name)==expected,"Supplemental checksum: "+name)
    for name,expected in summary["shared_inputs_sha256"].items():
        check(checksum(E/name)==expected,"Primary checksum: "+name)
    sample = table(OUT/"library_sample.csv")
    audit = table(OUT/"preprocessing.csv")
    library = table(OUT/"library.csv")
    pred = table(OUT/"predictions.csv")
    admet = table(OUT/"admet_all.csv")
    failed = table(OUT/"prediction_failures.csv")
    batch = table(OUT/"proposed_batch.csv")
    primary = table(E/"data/library.csv")
    with (E/"data/activity_known_structures.csv").open(encoding="utf-8-sig") as f:
        known = list(csv.DictReader(f))
    check(len(sample)==3584 and set(sample)==set(audit),"Source and preprocessing mismatch")
    check([int(r["hash_rank"]) for r in sample.values()]==list(range(513,4097)),"Source rank range")
    keys = [hashlib.sha256(("w13:"+cid).encode()).hexdigest() for cid in sample]
    check(keys==sorted(keys)==[s["sha256_w13_id"] for s in sample.values()],"Source rank order")
    check(set(library)=={cid for cid,r in audit.items() if r["status"]=="included"},"Library audit")
    check(set(pred)==set(admet) and set(library)==set(pred)|set(failed) and set(pred).isdisjoint(failed),"Prediction ID reconciliation")
    parents = {r["smiles"] for r in library.values()}
    check(len(parents)==len(library) and set(library).isdisjoint(primary),"Duplicate expansion parent or primary ID")
    check(set(library).isdisjoint(r["id"] for r in known) and parents.isdisjoint(r["smiles"] for r in known),"Known overlap")
    check(parents.isdisjoint(r["smiles"] for r in primary.values()),"Primary parent overlap")
    for cid,r in pred.items():
        check(r["smiles"]==library[cid]["smiles"] and r["scaffold"]==library[cid]["scaffold"],"Structure mismatch: "+cid)
        check(all(math.isfinite(float(r[k])) for k in ["pred_pIC50","pred_logS","train_max_tanimoto"]),"Nonfinite prediction: "+cid)
        for k in ("HIA_Hou","hERG","CYP3A4_Veith"):
            check(0<=float(r[k])<=1 and r[k]==admet[cid][k],"ADMET mismatch: "+cid)
        check((r["property_pass"]=="True")== (int(r["ro5_violations"])<=1 and float(r["pred_logS"])>=-4),"Property gate: "+cid)
    existing_scaffolds = {r["scaffold"] for r in primary.values()}
    new_scaffolds = {r["scaffold"] for r in library.values()}-existing_scaffolds
    check(summary["new_scaffolds_vs_primary"]==len(new_scaffolds),"Novel scaffold count")
    pool = [r for r in pred.values() if r["property_pass"]=="True" and r["scaffold"] in new_scaffolds]
    active = [r for r in pool if float(r["train_max_tanimoto"])>=rules["minimum_training_similarity_for_priority"]]
    active.sort(key=lambda r:(-float(r["pred_pIC50"]),r["id"]))
    exploration = sorted(pool,key=lambda r:(hashlib.sha256(("IIH-expansion-explore-v1:"+r["id"]).encode()).digest(),r["id"]))
    expected, used = [], set()
    for name,records,limit in [("priority",active,rules["priority_slots"]),("exploration",exploration,rules["exploration_slots"])]:
        start = len(expected)
        for r in records:
            if len(expected)-start>=limit:
                break
            if r["scaffold"] not in used:
                used.add(r["scaffold"])
                expected.append((r["id"],name))
    check(expected==[(r["id"],r["arm"]) for r in batch.values()],"Shortlist order or arm")
    check(all(r["docking_status"]=="not_docked" for r in batch.values()),"Supplemental docking tag")
    for cid,r in batch.items():
        for k in ("smiles","scaffold","pred_pIC50","train_max_tanimoto","hERG","HIA_Hou","CYP3A4_Veith","pred_logS"):
            check(r[k]==pred[cid][k],"Shortlist source mismatch: "+cid)
    receipt = {"status":"passed","sampled":len(sample),"unique_parents":len(library),"scored":len(pred),
               "failed":len(failed),"new_scaffolds":len(new_scaffolds),"shortlist_ids":[x[0] for x in expected],
               "primary_id_overlap":0,"known_structure_overlap":0,"docked":0,
               "summary_sha256":checksum(OUT/"summary.json")}
    (OUT/"verification.json").write_text(json.dumps(receipt,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(receipt))


if __name__=="__main__":
    main()
