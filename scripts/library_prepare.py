"""Rebuild the ChEMBL 37 W13 library, excluding available known target structures."""
import argparse
import csv
import hashlib
import io
import json
import zipfile
from pathlib import Path

from rdkit import Chem, rdBase
from rdkit.Chem.MolStandardize import rdMolStandardize as standardize
from rdkit.Chem.Scaffolds import MurckoScaffold


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "experiment/data"
CHOOSE = standardize.LargestFragmentChooser(preferOrganic=True)
UNCHARGE = standardize.Uncharger()


def write_csv(path, rows, fields):
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle))


def canonical_parent(smiles):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError("invalid SMILES")
    mol = UNCHARGE.uncharge(CHOOSE.choose(standardize.Cleanup(mol)))
    Chem.SanitizeMol(mol)
    if not any(atom.GetAtomicNum() == 6 for atom in mol.GetAtoms()):
        raise ValueError("no carbon in largest fragment")
    return mol


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, help="W13 student ZIP (needed for first extraction)")
    parser.add_argument("--known", type=Path, help="Known target structures, id and smiles columns")
    args = parser.parse_args()
    DATA.mkdir(parents=True, exist_ok=True)
    sample_path = DATA / "library_sample.csv"
    sample_provenance = DATA / "library_source.json"
    if args.archive is not None or not sample_path.exists():
        archive = args.archive or next(ROOT.glob("*/W13*.zip"))
        with zipfile.ZipFile(archive) as bundle:
            member = "experiment/audit.csv"
            source = bundle.read(member)
            sample = list(csv.DictReader(io.StringIO(source.decode("utf-8-sig"))))
        assert len(sample) == len({row["id"] for row in sample}) == 512
        ranks = [hashlib.sha256(("w13:" + row["id"]).encode()).digest() for row in sample]
        assert ranks == sorted(ranks)
        write_csv(sample_path, sample, ["id", "smiles"])
        sample_provenance.write_text(json.dumps({
            "release": "ChEMBL 37", "release_url": "https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/releases/chembl_37/",
            "sampling_source": archive.name, "archive_sha256": hashlib.sha256(archive.read_bytes()).hexdigest(),
            "member": member, "member_sha256": hashlib.sha256(source).hexdigest(),
            "original_fields_used": ["id", "smiles"], "sampling_method": "W13 screen.py selected 512 smallest SHA-256(w13:ID) digests from its release export of 2897819 rows. Verified the 512 unique supplied ID ordering; full export not needed to replay the deposited sample.",
            "sample_sha256": hashlib.sha256(sample_path.read_bytes()).hexdigest(),
        }, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    assert hashlib.sha256(sample_path.read_bytes()).hexdigest() == json.loads(sample_provenance.read_text(encoding="utf-8"))["sample_sha256"]
    sample = read_csv(sample_path)
    reference = args.known
    if reference is None and (DATA / "activity_known_structures.csv").is_file():
        reference = DATA / "activity_known_structures.csv"
    known = read_csv(reference) if reference else []
    known_smiles = {row["smiles"] for row in known}
    known_ids = {row["id"] for row in known}
    rows, seen = [], set()
    for original in sample:
        row = {"id": original["id"], "raw_smiles": original["smiles"], "smiles": "", "scaffold": "", "status": "included", "reason": ""}
        try:
            mol = canonical_parent(original["smiles"])
            row["smiles"] = Chem.MolToSmiles(mol)
            row["scaffold"] = MurckoScaffold.MurckoScaffoldSmiles(mol=mol) or "(acyclic)"
            if row["id"] in known_ids or row["smiles"] in known_smiles:
                row.update(status="excluded", reason="known_activity_id_or_parent")
            elif row["smiles"] in seen:
                row.update(status="excluded", reason="duplicate_parent")
            seen.add(row["smiles"])
        except (RuntimeError, ValueError) as exc:
            row.update(status="excluded", reason=str(exc))
        rows.append(row)
    included = [row for row in rows if row["status"] == "included"]
    assert len({row["smiles"] for row in included}) == len(included)
    assert not (known_smiles & {row["smiles"] for row in included})
    write_csv(DATA / "library_audit.csv", rows, ["id", "raw_smiles", "smiles", "scaffold", "status", "reason"])
    write_csv(DATA / "library.csv", included, ["id", "smiles", "scaffold"])
    metadata = {
        "rdkit": rdBase.rdkitVersion, "sample_size": len(sample), "library_size": len(included),
        "library_scaffolds": len({row["scaffold"] for row in included}),
        "known_reference": reference.name if reference else None,
        "known_reference_sha256": hashlib.sha256(reference.read_bytes()).hexdigest() if reference else None,
        "known_reference_rows": len(known), "sample_sha256": hashlib.sha256(sample_path.read_bytes()).hexdigest(),
        "library_sha256": hashlib.sha256((DATA / "library.csv").read_bytes()).hexdigest(),
    }
    (DATA / "library_manifest.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(metadata))


if __name__ == "__main__":
    main()
