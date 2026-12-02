"""Independently check the W13 hash sample against the official ChEMBL 37 release."""
import argparse
import csv
import gzip
import hashlib
import heapq
import json
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
RELEASE = "https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/releases/chembl_37/"
FILE_NAME = "chembl_37_chemreps.txt.gz"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("chemreps", type=Path)
    parser.add_argument("checksums", type=Path)
    parser.add_argument("--next-count", type=int, default=0, help="Export this many immediately following hash ranks")
    parser.add_argument("--output", type=Path, help="A new CSV path for the optional independent extension cohort")
    args = parser.parse_args()
    if args.next_count < 0 or bool(args.next_count) != bool(args.output):
        parser.error("Use a positive --next-count with --output, or omit both.")
    if args.output and args.output.exists():
        parser.error("Choose a new extension path; existing files are preserved.")
    checksums = dict(line.split()[::-1] for line in args.checksums.read_text().splitlines() if line.strip())
    with args.chemreps.open("rb") as source:
        release_sha = hashlib.file_digest(source, "sha256").hexdigest()
    assert release_sha == checksums[FILE_NAME], "ChEMBL SHA-256 mismatch"
    data = ROOT / "experiment/data"
    with (data / "library_sample.csv").open(encoding="utf-8-sig", newline="") as source:
        supplied = list(csv.DictReader(source))
    n_rows = 0
    def all_ranks():
        nonlocal n_rows
        with gzip.open(args.chemreps, "rb") as src:
            assert src.readline().strip().split(b"\t")[:2] == [b"chembl_id", b"canonical_smiles"]
            for line in src:
                cid, smiles, _ = line.split(b"\t", 2)
                n_rows += 1
                yield hashlib.sha256(b"w13:" + cid).digest(), cid, smiles
    ranked = heapq.nsmallest(len(supplied) + args.next_count, all_ranks())
    chosen = ranked[:len(supplied)]
    results = {
        "file": FILE_NAME, "source": RELEASE + FILE_NAME, "checksum_source": RELEASE + "checksums.txt",
        "official_sha256": release_sha, "release_rows": n_rows, "hash_order": "SHA256(UTF8('w13:' + chembl_id)) ascending",
        "n_sample": len(supplied),
        "n_id_and_order_match": sum(cid.decode() == r["id"] for (_, cid, _), r in zip(chosen, supplied)),
        "n_exact_id_smiles_match": sum(cid.decode() == r["id"] and smi.decode() == r["smiles"]
                                      for (_, cid, smi), r in zip(chosen, supplied)),
    }
    (data / "library_release_verification.json").write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(results))
    if results["n_exact_id_smiles_match"] != len(supplied):
        raise SystemExit("Full release differs from the deposited W13 sample; review the comparison.")
    if args.output:
        extension = ranked[len(supplied):]
        if len(extension) != args.next_count:
            raise ValueError("Requested cohort exceeds release size.")
        args.output.parent.mkdir(parents=True, exist_ok=True)
        with args.output.open("x", encoding="utf-8", newline="") as f:
            writer = csv.writer(f)
            writer.writerow(["id", "smiles", "hash_rank", "sha256_w13_id"])
            writer.writerows((cid.decode(), smiles.decode(), rank, value.hex())
                             for rank, (value, cid, smiles) in enumerate(extension, len(supplied) + 1))


if __name__ == "__main__":
    main()
