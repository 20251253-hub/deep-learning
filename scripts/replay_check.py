"""Check the submission data at a specific Git commit in a clean, independent clone."""
import argparse
import hashlib
import json
import subprocess
import sys
import tempfile
from datetime import datetime, timezone
from pathlib import Path


def command(args, cwd):
    return subprocess.check_output(args, cwd=cwd, text=True, encoding="utf-8")


def evidence(root):
    return json.loads(command([sys.executable, "-X", "utf8", "scripts/report_evidence.py"], root))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--git", default="git")
    args=parser.parse_args()
    root=Path.cwd()
    rev=command([args.git, "rev-parse", "HEAD"], root).strip()
    actual=evidence(root)
    with tempfile.TemporaryDirectory(prefix="iih-replay-") as temporary:
        clone=Path(temporary)/"repo"
        command([args.git,"clone","--quiet","--no-local",str(root),str(clone)],root)
        assert command([args.git,"rev-parse","HEAD"],clone).strip()==rev
        clean=evidence(clone)
        if clean!=actual:
            raise ValueError("Clean-clone report facts differ from the workspace")
        finalists=clone/"experiment/selection/finalists.csv"
        finalists.rename(finalists.with_suffix(".hidden"))
        check=subprocess.run([sys.executable,"-X","utf8","scripts/report_evidence.py"],cwd=clone,
                             capture_output=True,text=True,encoding="utf-8")
        if check.returncode==0 or "finalists.csv" not in check.stderr:
            raise ValueError("Missing candidate evidence was not identified")
    facts_bytes=json.dumps(clean,ensure_ascii=False,sort_keys=True,separators=(",",":")).encode()
    receipt={"tested_commit":rev,"utc":datetime.now(timezone.utc).isoformat(),
             "test":"offline clean-clone preflight and missing-input check",
             "evidence_sha256":hashlib.sha256(facts_bytes).hexdigest(),"ids":[r["id"] for r in clean["finalists"]],
             "counts":clean["counts"],"figure_sha256":{f["file"]:f["figure_sha256"] for f in clean["figures"]},
             "negative_check":"missing finalists.csv rejected"}
    path=root/"experiment/repro/fresh_clone_report_evidence.json"
    path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(receipt,ensure_ascii=False,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(receipt,ensure_ascii=False))


if __name__=="__main__":
    main()
