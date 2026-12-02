"""Build the two-target evidence table. Run from the repository root."""
import csv
import gzip
import hashlib
import json
import time
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from pathlib import Path
from urllib.request import Request, urlopen


OUT = Path("experiment/target_review")
TARGETS = [
    ("CHEMBL4235", "IIH", "11β-HSD1", "2ILT", "NN1", "NADP", "10.1093/braincomms/fcz050",
     "선정", "IIH 환자 대상 2상에서 12주 두개내압의 군 간 차이가 유의하지 않았다(P=0.20). 효소 억제 실험 후보를 제안한다."),
    ("CHEMBL1827", "발기부전", "PDE5A", "1UDT", "VIA", "Zn/Mg", "10.1056/NEJM199805143382001",
     "비교", "실데나필의 위약대조 임상 근거와 결합 구조가 있다. 이번 화합물 선별은 IIH 관련 표적에 집중한다."),
]


def fetch(url):
    cache = Path(".work/target-review") / (hashlib.sha256(url.encode()).hexdigest() + ".json")
    if cache.exists():
        return json.loads(cache.read_bytes())
    cache.parent.mkdir(parents=True, exist_ok=True)
    for attempt in range(4):
        try:
            with urlopen(Request(url, headers={"User-Agent": "W13-course-project/1.0"}), timeout=75) as r:
                data = json.load(r)
            cache.write_text(json.dumps(data, ensure_ascii=False), encoding="utf-8")
            return data
        except OSError as error:
            if attempt == 3:
                raise RuntimeError(f"{url} returned {error}") from error
            time.sleep(2 ** attempt)


MIRROR = "https://scigantic-chembl.s3.amazonaws.com/chembl_37/parquet/"


def measurements():
    import duckdb
    with duckdb.connect(config={"threads": 3}) as db:
        for table in ("target_dictionary", "assays", "activities", "molecule_dictionary"):
            db.execute(f"CREATE VIEW {table} AS SELECT * FROM read_parquet('{MIRROR}{table}.parquet')")
        query = """SELECT t.chembl_id target_id, t.organism, t.target_type, a.activity_id,
                          m.chembl_id molecule_chembl_id, s.chembl_id assay_chembl_id, a.standard_value
                   FROM target_dictionary t JOIN assays s USING (tid) JOIN activities a USING (assay_id)
                   JOIN molecule_dictionary m USING (molregno)
                   WHERE t.chembl_id IN ('CHEMBL4235','CHEMBL1827') AND t.organism='Homo sapiens'
                   AND t.target_type='SINGLE PROTEIN' AND s.assay_type='B' AND s.confidence_score=9
                   AND a.standard_type='IC50' AND a.standard_relation='=' AND a.standard_units='nM'
                   AND a.standard_value>0 AND COALESCE(a.data_validity_comment,'')=''
                   AND COALESCE(a.potential_duplicate,0)=0 ORDER BY a.activity_id"""
        result = db.execute(query)
        fields = [column[0] for column in result.description]
        return [dict(zip(fields, row)) for row in result.fetchall()]


def write_table(path, header, rows, sep=","):
    with path.open("w", encoding="utf-8-sig", newline="") as f:
        writer = csv.writer(f, delimiter=sep)
        writer.writerow(header)
        writer.writerows(rows)


def target_evidence(record, measurements):
    target, disease, protein, pdb, ligand, cofactor, doi, decision, limits = record
    valid = [r for r in measurements if r["target_id"] == target]
    unique = len({r["molecule_chembl_id"] for r in valid})
    assert unique > 0
    pdb_url = "https://www.ebi.ac.uk/pdbe/api/pdb/entry/experiment/" + pdb.lower()
    meta_url = "https://www.ebi.ac.uk/chembl/explore/target/" + target
    paper_url = "https://api.crossref.org/works/" + doi
    entry, paper = (fetch(u) for u in (pdb_url, paper_url))
    payload = {"release": "ChEMBL_37", "mirror": MIRROR, "measurements": valid, "entry": entry,
               "paper": paper["message"]["title"], "retrieved_utc": datetime.now(timezone.utc).isoformat()}
    snapshot = OUT / (target + ".json.gz")
    snapshot.write_bytes(gzip.compress(json.dumps(payload, ensure_ascii=False).encode(), mtime=0))
    digest = hashlib.sha256(snapshot.read_bytes()).hexdigest()
    links = [(target, kind, url, snapshot.name, digest) for kind, url in [
        ("ChEMBL37_mirror", MIRROR + "_index.json"), ("target", meta_url),
        ("PDB", pdb_url), ("clinical_trial", "https://doi.org/" + doi)]]
    return (disease, protein, target, valid[0]["organism"], len(valid), unique, pdb,
            entry[pdb.lower()][0]["resolution"], ligand, cofactor, decision, limits), links


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    records = measurements()
    with ThreadPoolExecutor(max_workers=2) as pool:
        result = list(pool.map(lambda record: target_evidence(record, records), TARGETS))
    write_table(OUT / "comparison.csv",
                ["disease", "protein", "target_id", "species", "ic50_records", "unique_ids", "pdb",
                 "resolution_A", "ligand", "cofactor", "decision", "interpretation"], [r[0] for r in result])
    write_table(OUT / "sources.tsv", ["target_id", "kind", "url", "snapshot", "sha256"],
                [row for _, sources in result for row in sources], "\t")
    print([(row[2], row[4:6]) for row, _ in result])
