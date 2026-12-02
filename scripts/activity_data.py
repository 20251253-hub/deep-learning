"""Fetch and curate human HSD11B1 inhibition data. Run from the repository root."""
import argparse
import csv
import gzip
import hashlib
import json
import math
import statistics
import time
import urllib.parse
import urllib.request
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

DATA = Path("experiment/data")
RAW = DATA / "activity_source"
TARGET = "CHEMBL4235"
BASE = "https://www.ebi.ac.uk/chembl/api/data/"
ACTIVITY_FIELDS = (
    "activity_id,assay_chembl_id,document_chembl_id,molecule_chembl_id,canonical_smiles,"
    "standard_type,standard_relation,standard_units,standard_value,potential_duplicate,data_validity_comment"
)
ASSAY_FIELDS = (
    "assay_chembl_id,target_chembl_id,confidence_score,assay_type,bao_format,"
    "bao_label,description,assay_organism,variant_sequence"
)


def request(url):
    for attempt in range(4):
        try:
            with urllib.request.urlopen(url, timeout=60) as reply:
                return json.load(reply)
        except OSError:
            if attempt == 3:
                raise
            time.sleep(2 ** attempt)


def archive(resource, rows, url):
    dest = RAW / (resource + ".json.gz")
    blob = json.dumps(rows, ensure_ascii=False, separators=(",", ":")).encode()
    dest.write_bytes(gzip.compress(blob, mtime=0))
    print(resource, len(rows), flush=True)
    return {"url": url, "sha256_gzip": hashlib.sha256(dest.read_bytes()).hexdigest(), "rows": len(rows)}


def fetch(resource, fields, identifier, plural):
    query = {"target_chembl_id": TARGET, "only": fields, "limit": 1000,
             "order_by": identifier}
    url = BASE + resource + ".json?" + urllib.parse.urlencode(query)
    first = request(url)
    count = first["page_meta"]["total_count"]
    step = first["page_meta"]["limit"]
    urls = [url + "&offset=" + str(n) for n in range(step, count, step)]
    with ThreadPoolExecutor(max_workers=3) as pool:
        pages = [first, *pool.map(request, urls)]
    rows = [row for page in pages for row in page[plural]]
    assert len(rows) == count == len({r[identifier] for r in rows}), "Pagination changed during download"
    return archive(resource, rows, url)


def download():
    RAW.mkdir(parents=True, exist_ok=True)
    version = request(BASE + "status.json")
    target = request(BASE + "target/" + TARGET + ".json")
    assert target["organism"] == "Homo sapiens" and target["target_type"] == "SINGLE PROTEIN"
    assert any(c["accession"] == "P28845" for c in target["target_components"])
    with ThreadPoolExecutor(max_workers=2) as pool:
        activities = pool.submit(fetch, "activity", ACTIVITY_FIELDS, "activity_id", "activities")
        assays = pool.submit(fetch, "assay", ASSAY_FIELDS, "assay_chembl_id", "assays")
    meta = {"retrieved_utc": datetime.now(timezone.utc).isoformat(), "release": version,
            "target": target, "activity": activities.result(), "assay": assays.result()}
    assert request(BASE + "status.json")["chembl_db_version"] == version["chembl_db_version"]
    (RAW / "manifest.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")


def fetch_release():
    """Read only needed columns from the public ChEMBL 37 SQLite-to-Parquet mirror."""
    import duckdb
    bucket = "https://scigantic-chembl.s3.amazonaws.com/chembl_37/parquet/"
    upstream = "https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/releases/chembl_37/"
    RAW.mkdir(parents=True, exist_ok=True)
    db = duckdb.connect(config={"threads":4})
    tables = ["target_dictionary", "target_components", "component_sequences", "assays",
              "bioassay_ontology", "docs", "molecule_dictionary", "activities", "compound_structures"]
    for name in tables:
        url = bucket + name + ".parquet"
        db.execute(f"CREATE VIEW {name} AS SELECT * FROM read_parquet('{url}')")
    def rows(query, params=()):
        cursor = db.execute(query, params)
        keys = [s[0] for s in cursor.description]
        return [dict(zip(keys, row, strict=True)) for row in cursor.fetchall()]
    target = rows("""SELECT t.tid, t.chembl_id, t.pref_name, t.organism, t.target_type, s.accession
                     FROM target_dictionary t JOIN target_components c USING(tid)
                     JOIN component_sequences s USING(component_id) WHERE t.chembl_id = ?""", [TARGET])[0]
    assert target["accession"] == "P28845" and target["organism"] == "Homo sapiens"
    assert target["target_type"] == "SINGLE PROTEIN"
    db.execute("CREATE TEMP TABLE selected_assays AS SELECT * FROM assays WHERE tid=?", [target["tid"]])
    print("Target verified, exporting assays and activity rows", flush=True)
    assay = rows("""SELECT a.chembl_id AS assay_chembl_id, ? AS target_chembl_id, a.confidence_score,
      a.assay_type, a.bao_format, b.label AS bao_label, a.description, a.assay_organism,
      a.variant_id AS variant_sequence FROM selected_assays a
      LEFT JOIN bioassay_ontology b ON b.bao_id=a.bao_format ORDER BY a.assay_id""", [TARGET])
    db.execute("""CREATE TEMP TABLE selected_activity AS SELECT a.activity_id, a.assay_id, a.doc_id,
      a.molregno, a.standard_type, a.standard_relation, a.standard_units, a.standard_value,
      a.potential_duplicate, a.data_validity_comment FROM activities a SEMI JOIN selected_assays USING(assay_id)""")
    activity = rows("""SELECT a.activity_id, s.chembl_id AS assay_chembl_id, d.chembl_id AS document_chembl_id,
      m.chembl_id AS molecule_chembl_id, c.canonical_smiles, a.standard_type, a.standard_relation,
      a.standard_units, a.standard_value, a.potential_duplicate, a.data_validity_comment
      FROM selected_activity a JOIN selected_assays s USING(assay_id) LEFT JOIN docs d ON d.doc_id=a.doc_id
      LEFT JOIN molecule_dictionary m USING(molregno) LEFT JOIN compound_structures c USING(molregno)
      ORDER BY a.activity_id""")
    assert len(activity) == len({r["activity_id"] for r in activity}) == db.execute("SELECT COUNT(*) FROM selected_activity").fetchone()[0]
    meta = {"retrieved_utc": datetime.now(timezone.utc).isoformat(), "release":"ChEMBL_37",
            "upstream":upstream, "attribution":"ChEMBL data from EMBL-EBI, CC BY-SA 3.0",
            "mirror_index":bucket+"_index.json", "parquet_tables":tables, "target":target,
            "selection":"all assays and all activities assigned to CHEMBL4235",
            "activity":archive("activity", activity, bucket), "assay":archive("assay", assay, bucket)}
    (RAW / "manifest.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")


def write_csv(path, rows, fields):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def rejection(record, assay, smiles):
    if not smiles:
        return "missing_or_invalid_structure"
    if record["standard_type"] != "IC50" or record["standard_units"] != "nM" or record["standard_relation"] != "=":
        return "not_exact_IC50_nM"
    value = float(record["standard_value"] or 0)
    if not math.isfinite(value) or value <= 0:
        return "invalid_value"
    if record["data_validity_comment"] or record["potential_duplicate"]:
        return "validity_or_duplicate_flag"
    if assay["confidence_score"] != 9 or assay["assay_type"] != "B":
        return "not_direct_binding_assay"
    if assay["variant_sequence"]:
        return "variant_sequence"
    if assay["bao_label"] != "single protein format":
        return "not_single_protein_format"
    description = (assay["description"] or "").lower()
    if "unknown origin" in description or "unknown species" in description:
        return "species_explicitly_unknown"
    if "human plasma" in description:
        return "plasma_matrix"
    if "cortisol as substrate" in description:
        return "explicit_oxidase_direction"
    return ""


def curate():
    from rdkit import Chem
    from rdkit.Chem.MolStandardize import rdMolStandardize as std
    from rdkit.Chem.Scaffolds import MurckoScaffold
    from sklearn.model_selection import GroupShuffleSplit
    from functools import lru_cache
    import numpy as np

    fragment = std.LargestFragmentChooser(preferOrganic=True)
    uncharger = std.Uncharger()

    @lru_cache(maxsize=None)
    def normalize(smiles):
        mol = Chem.MolFromSmiles(smiles) if smiles else None
        if mol is None:
            return ""
        try:
            mol = uncharger.uncharge(fragment.choose(std.Cleanup(mol)))
            return Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)
        except (ValueError, RuntimeError):
            return ""

    manifest = json.loads((RAW / "manifest.json").read_text())
    def source(resource):
        blob = (RAW / (resource + ".json.gz")).read_bytes()
        assert hashlib.sha256(blob).hexdigest() == manifest[resource]["sha256_gzip"]
        return json.loads(gzip.decompress(blob))

    assays = {r["assay_chembl_id"]: r for r in source("assay")}
    activities = source("activity")
    known = set()
    eligible = defaultdict(list)
    audit = []
    for r in activities:
        smiles = normalize(r["canonical_smiles"])
        if smiles:
            known.add((r["molecule_chembl_id"], smiles))
        assay = assays[r["assay_chembl_id"]]
        reason = rejection(r, assay, smiles)
        row = {"activity_id": r["activity_id"], "id": r["molecule_chembl_id"], "smiles": smiles,
               "assay": r["assay_chembl_id"], "document": r["document_chembl_id"], "pIC50": "",
               "status": reason or "eligible"}
        if not reason:
            row["pIC50"] = 9 - math.log10(float(r["standard_value"]))
            eligible[smiles].append(row)
        audit.append(row)

    clean = []
    for smiles, rows in sorted(eligible.items()):
        values = [r["pIC50"] for r in rows]
        if max(values) - min(values) > 1:
            for row in rows:
                row["status"] = "repeat_range_gt_one_log"
            continue
        for row in rows:
            row["status"] = "included"
        mol = Chem.MolFromSmiles(smiles)
        scaffold = MurckoScaffold.MurckoScaffoldSmiles(mol=mol, includeChirality=False) or "(acyclic)"
        clean.append({"id": min(r["id"] for r in rows), "smiles": smiles, "scaffold": scaffold,
                      "pIC50": statistics.median(values), "n_measurements": len(rows),
                      "range_pIC50": max(values) - min(values)})
    clean.sort(key=lambda r: r["id"])
    assert len({r["id"] for r in clean}) == len(clean)
    write_csv(DATA / "activity_known_structures.csv", (dict(id=i, smiles=s) for i,s in sorted(known)), ["id","smiles"])
    write_csv(DATA / "activity_audit.csv", audit, audit[0].keys())
    write_csv(DATA / "activity_clean.csv", clean, clean[0].keys())

    groups = np.array([r["scaffold"] for r in clean])
    trainval, test = next(GroupShuffleSplit(n_splits=1, test_size=.15, random_state=13).split(groups, groups=groups))
    tr, va = next(GroupShuffleSplit(n_splits=1, test_size=.15/.85, random_state=14)
                  .split(trainval, groups=groups[trainval]))
    split = {}
    for label,indices in [("train",trainval[tr]),("val",trainval[va]),("test",test)]:
        for i in indices:
            split[int(i)] = label
    split_rows = [{"id": r["id"], "scaffold": r["scaffold"], "split": split[i]} for i,r in enumerate(clean)]
    assert all(len({r["split"] for r in split_rows if r["scaffold"] == sc}) == 1 for sc in set(groups))
    write_csv(DATA / "splits.csv", split_rows, split_rows[0].keys())
    counts = {"status": dict(Counter(r["status"] for r in audit)), "raw": len(audit),
              "known_id_structure_pairs": len(known), "unique_clean_parents": len(clean),
              "scaffolds": len(set(groups)), "split": dict(Counter(split.values()))}
    (DATA / "activity_counts.json").write_text(json.dumps(counts, indent=2), encoding="utf-8")
    print(json.dumps(counts, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["download", "mirror", "curate"])
    args = parser.parse_args()
    {"download":download, "mirror":fetch_release, "curate":curate}[args.action]()
