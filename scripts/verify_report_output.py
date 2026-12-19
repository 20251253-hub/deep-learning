"""Judge one report-generation run against the skill's output contract.

Usage:
    python scripts/verify_report_output.py --report-dir report

Prints a JSON verdict and exits non-zero when the run failed, so repeated
runs can be scored without reading them by eye.
"""
import argparse
import json
import sys
from pathlib import Path

REQUIRED_TOPICS = {
    "disease_target": ("질병", "표적", "단백질", "IIH", "11β-HSD1", "11b-HSD1"),
    "model_choice": ("모델", "선정", "Random forest", "D-MPNN", "GNINA"),
    "final_structure": ("구조", "후보", "골격", "CHEMBL"),
    "search_expansion": ("확장", "탐색", "추가", "표본"),
}

QUESTION_MARKERS = ("어떤 방향", "무엇을 원하", "알려주세요", "선택해", "어느 쪽",
                    "which format", "would you like", "please specify", "할까요")


def collect_text(payload):
    out = []

    def walk(node):
        if isinstance(node, str):
            out.append(node)
        elif isinstance(node, list):
            for item in node:
                walk(item)
        elif isinstance(node, dict):
            for value in node.values():
                walk(value)

    walk(payload)
    return "\n".join(out)


def verify(report_dir, root):
    problems = []
    source = report_dir / "solar_report.json"
    result = {"report_dir": str(report_dir), "json_present": source.exists()}
    if not source.exists():
        problems.append("solar_report.json was not written")
        return result, problems

    try:
        payload = json.loads(source.read_text(encoding="utf-8-sig"))
    except (ValueError, OSError) as error:
        problems.append(f"solar_report.json does not parse: {error}")
        return result, problems

    for field in ("title", "summary", "sections"):
        if not payload.get(field):
            problems.append(f"missing required field: {field}")
    sections = payload.get("sections") or []
    result["sections"] = len(sections)

    text = collect_text(payload)
    result["characters"] = len(text)

    missing = [name for name, words in REQUIRED_TOPICS.items()
               if not any(word.lower() in text.lower() for word in words)]
    result["topics_missing"] = missing
    if missing:
        problems.append(f"required topics absent: {', '.join(missing)}")

    asked = [marker for marker in QUESTION_MARKERS if marker.lower() in text.lower()]
    result["question_markers"] = asked
    if asked:
        problems.append(f"the report asks the reader a question: {', '.join(asked)}")

    index = root / "experiment" / "figures" / "index.json"
    registered = set()
    if index.exists():
        registered = {entry["file"] for entry in json.loads(index.read_text(encoding="utf-8"))}
    registered |= {"experiment/docking/redock_overlay.png"}

    used = []
    for section in sections:
        for figure in (section.get("figures") or []):
            used.append(figure.get("path"))
    result["figures_used"] = len(used)
    unknown = [p for p in used if p not in registered]
    result["figures_unregistered"] = unknown
    if unknown:
        problems.append(f"figures not in index.json: {', '.join(map(str, unknown))}")
    for path in used:
        if path and not (root / path).exists():
            problems.append(f"figure file is absent: {path}")

    tables = sum(len(section.get("tables") or []) for section in sections)
    result["tables"] = tables

    docx = report_dir / "final.docx"
    result["docx_present"] = docx.exists()
    result["docx_bytes"] = docx.stat().st_size if docx.exists() else 0
    if not docx.exists():
        problems.append("final.docx was not rendered")

    return result, problems


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--report-dir", type=Path, default=Path("report"))
    parser.add_argument("--root", type=Path, default=Path("."))
    args = parser.parse_args()
    result, problems = verify(args.report_dir.resolve(), args.root.resolve())
    result["problems"] = problems
    result["verdict"] = "PASS" if not problems else "FAIL"
    print(json.dumps(result, ensure_ascii=False, indent=2))
    sys.exit(0 if not problems else 1)


if __name__ == "__main__":
    main()
