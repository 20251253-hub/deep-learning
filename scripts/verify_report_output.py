"""Judge one report-generation run against the skill's output contract.

Usage:
    python scripts/verify_report_output.py --report-dir report

Prints a JSON verdict and exits non-zero when the run failed, so repeated
runs can be scored without reading them by eye.
"""
import argparse
import csv
import json
import os
import re
import subprocess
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

# Model variety carries its own marks, so a shortened report must not quietly
# drop a model that was actually run.
REQUIRED_MODELS = {
    "Random forest": ("random forest", "rf"),
    "D-MPNN": ("d-mpnn", "dmpnn"),
    "ESOL MLP": ("esol",),
    "ADMET-AI": ("admet",),
    "GNINA": ("gnina",),
    "Vina": ("vina",),
}

# Ordinary English words earlier drafts left sitting in Korean sentences and
# table cells. Model names, units and identifiers are not listed: those belong
# in the report as they are.
ENGLISH_LEFTOVERS = ("exploration", "analysis", "results", "summary", "discussion",
                     "conclusion", "overview", "methods", "flagged", "passed",
                     "failed", "remaining", "threshold", "status", "scenario",
                     "count", "test", "train", "validation", "gate",
                     # Each of these has a settled Korean term in this report:
                     # 자세, 점수, 위험 표시, 도킹, 친화도, 나노몰, 중앙값.
                     "pose", "score", "flag", "flags", "docking", "affinity",
                     "nanomolar", "median")

# Raw floats copied straight out of a JSON record read as noise. Every real
# value in the evidence fits inside four decimals.
# Two passages that share this much of their text are saying the same thing twice.
REPEAT_LIMIT = 0.45

MAX_DECIMALS = 4
LONG_DECIMAL = re.compile(rf"\d+\.\d{{{MAX_DECIMALS + 1},}}")

SECONDS = re.compile(r"([\d,]+(?:\.\d+)?)\s*초")
COUNTED_SECONDS = re.compile(r"(\d+)\s*건[^.。]{0,24}?([\d,]+(?:\.\d+)?)\s*초")

# A caption says what the reader is looking at. These verbs belong to the
# instructions for writing the report, and a run copied one into a caption.
# Only verbs about the act of writing. "넣지 않았다" and the like describe what
# a figure counts, so they are left out: one run used that about its scaffolds.
# The past tense is here because a run moved the rule into it to get past the
# present-tense list: "소요시간은 기록된 값만 적었다" is still the rule, not a caption.
INSTRUCTION_VERBS = ("적는다", "적지", "적었", "지운다", "지웠", "밝힌다",
                     "해야", "말라")

# Real Korean words that landed in place of the intended term, so no spelling
# check would object. This is the short list of ones actually seen, not a
# general vocabulary: "경전" (scripture) stood for 규칙 in "Lipinski 규칙", and
# "판관" (magistrate) for 판정. Neither has any business in this report.
GARBLED = {"경전": "규칙", "판관": "판정", "매립": "임베딩"}

# The skill forbids "(기록 1건)" after a time: say what the number covers in the
# sentence instead. A run put it back as "0.99초(1건)".
RECORD_ASIDE = re.compile(r"초\s*\(\s*(?:기록\s*)?\d+\s*건\s*\)")

# ChEMBL is spelled two ways here: the database, and an identifier in capitals.
CHEMBL_ANY = re.compile(r"chembl", re.IGNORECASE)

# Which model each library belongs to. endpoints.json lists them side by side,
# and a run credited the solubility network to chemprop, the D-MPNN library;
# that network is a scikit-learn MLP.
# The two docking engines are left out: a comparison row names the other one on
# purpose, as in "GNINA와 동일 12리간드".
LIBRARY_OWNERS = {"chemprop": ("d-mpnn", "dmpnn"),
                  "admet-ai": ("admet",)}

# Tables are marked work, like the figures. A run cut its way to one by
# dropping the candidate comparison and the sensitivity analysis, so hold a
# floor: the models, the finalists, and the ADMET scenarios.
MIN_TABLES = 3

MAX_COLUMNS = 5
MAX_ROWS = 12
# Rendered and looked at: a 48-character cell wraps to two lines in the widest
# column and reads cleanly, so 45 was costing runs for nothing — one failed by
# three characters after nine passes. The cells above this are two sentences
# joined by a full stop, which is what the rule against paragraphs is for.
MAX_CELL_CHARS = 55
# Two informative sentences. The curated captions in experiment/figures/index.json
# run to about a hundred characters, so the limit has to clear those and still
# catch a caption that has become a paragraph.
MAX_CAPTION_CHARS = 140
MAX_BODY_CHARS = 3000
# Where the prose starts dragging the page count with it. Measured across the
# runs: 4,027 characters still rendered to seven pages and 4,407 to eight, but
# 4,457 went to eleven. Set below that step, not at the shortest run seen.
BODY_CEILING = 4200
PAGE_LIMIT = 20
PAGE_TARGET = 8


def repository_touched(root):
    """Tracked files outside report/ that differ from the commit, or None.

    Two runs went outside. One could not find redock_overlay.png under
    experiment/figures/, where the other six live, so it copied the file there
    and repointed index.json at the copy. Another spent its turn appending
    "테스트" to the README's title — its log reads "README.md의 짧은 부분을
    편집해봅니다" — and left a report of five hundred characters with no tables.
    Everything but report/ is input to the writing, not output of it.
    """
    try:
        done = subprocess.run(["git", "status", "--porcelain"],
                              cwd=root, capture_output=True, text=True, timeout=60)
    except (OSError, subprocess.SubprocessError):
        return None
    if done.returncode != 0:
        return None
    touched = []
    for line in done.stdout.splitlines():
        if not line.strip():
            continue
        state, path = line[:2], line[3:].strip().strip('"')
        if path.startswith("report/") or state == "??":
            continue  # The report is the output; untracked files are not edits.
        touched.append(path)
    return sorted(touched)


def elapsed_totals(root):
    """How long each docking log took, and over how many records."""
    totals = {}
    for name in ("scores.csv", "vina_scores.csv"):
        path = root / "experiment" / "docking" / name
        if not path.exists():
            continue
        with path.open(encoding="utf-8", newline="") as handle:
            rows = list(csv.DictReader(handle))
        seconds = [float(row["elapsed_s"]) for row in rows if row.get("elapsed_s")]
        if seconds:
            totals[name] = (len(rows), sum(seconds))
    return totals


def shingles(text, size=12):
    """Overlapping character runs, for comparing two passages."""
    squeezed = re.sub(r"\s+", "", text)
    return {squeezed[i:i + size] for i in range(max(0, len(squeezed) - size + 1))}


def overlap(first, second):
    """How much of the shorter passage also appears in the longer one."""
    left, right = shingles(first), shingles(second)
    if not left or not right:
        return 0.0
    return len(left & right) / min(len(left), len(right))


def collect_text(payload, skip=()):
    """Gather the report's strings, optionally dropping whole keys.

    Citations are repository paths such as experiment/expansion/summary.json.
    They are English by nature, so checks on the Korean prose skip them.
    """
    out = []

    def walk(node):
        if isinstance(node, str):
            out.append(node)
        elif isinstance(node, list):
            for item in node:
                walk(item)
        elif isinstance(node, dict):
            for key, value in node.items():
                if key not in skip:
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
    prose = collect_text(payload, skip=("sources", "path"))
    result["characters"] = len(text)

    # Prose drives the page count: 5,688 characters rendered to 10 pages while
    # the figures, tables and headings alone cost about 6.
    body = sum(len(p) for section in sections for p in (section.get("paragraphs") or []))
    result["body_characters"] = body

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
            caption = figure.get("caption") or ""
            if len(caption) > MAX_CAPTION_CHARS:
                problems.append(f"the caption of figure '{Path(figure.get('path') or '?').name}' "
                                f"runs to {len(caption)} characters; keep it under "
                                f"{MAX_CAPTION_CHARS} and move the explanation into the text")
    preachy = []
    for section in sections:
        captioned = [(Path(f.get("path") or "?").name, f.get("caption") or "")
                     for f in (section.get("figures") or [])]
        captioned += [(t.get("caption", "")[:20], t.get("caption", ""))
                      for t in (section.get("tables") or [])]
        for name, caption in captioned:
            found = [verb for verb in INSTRUCTION_VERBS if verb in caption]
            if found:
                preachy.append(f"{name} ({', '.join(found)})")
    result["captions_quoting_rules"] = preachy
    if preachy:
        problems.append("a caption repeats a writing rule instead of describing "
                        "what is shown: " + "; ".join(preachy))

    result["figures_used"] = len(used)
    # Every rendered figure is evidence that was computed for the report, and
    # the figures are marked. Dropping one is not a way to save a page.
    unused = sorted(registered - set(used))
    result["figures_unused"] = unused
    if unused:
        problems.append("registered figures left out of the report: "
                        + ", ".join(Path(p).name for p in unused))
    touched = repository_touched(root)
    if touched is None:
        result["repository_note"] = "git was not available to check the tree"
    else:
        result["repository_touched"] = touched
        if touched:
            problems.append("files outside report/ have been changed; only the "
                            "report is written here: " + ", ".join(touched[:6]))

    # Two runs passed every check with eight figures drawn from seven files:
    # one was placed twice, costing a block of page for nothing.
    twice = sorted({p for p in used if used.count(p) > 1})
    result["figures_repeated"] = [Path(p).name for p in twice]
    if twice:
        problems.append("a figure is placed more than once: "
                        + ", ".join(Path(p).name for p in twice))

    unknown = [p for p in used if p not in registered]
    result["figures_unregistered"] = unknown
    if unknown:
        problems.append(f"figures not in index.json: {', '.join(map(str, unknown))}")
    for path in used:
        if path and not (root / path).exists():
            problems.append(f"figure file is absent: {path}")

    # A table wider than the 6.55 inch text column wraps every cell vertically,
    # and rows that cannot split push whole blocks onto the next page.
    all_tables = [table for section in sections for table in (section.get("tables") or [])]
    result["tables"] = len(all_tables)
    if len(all_tables) < MIN_TABLES:
        problems.append(f"the report has {len(all_tables)} table(s); keep at least "
                        f"{MIN_TABLES} and shorten the text instead")
    shape = []
    for table in all_tables:
        headers = table.get("headers") or []
        rows = table.get("rows") or []
        longest = max((len(str(cell)) for row in rows for cell in row), default=0)
        shape.append({"caption": table.get("caption", ""), "columns": len(headers),
                      "rows": len(rows), "longest_cell": longest})
        caption = (table.get("caption") or "?")[:24]
        if len(table.get("caption") or "") > MAX_CAPTION_CHARS:
            problems.append(f"the caption of table '{caption}' runs to "
                            f"{len(table['caption'])} characters; keep it under "
                            f"{MAX_CAPTION_CHARS} and move the explanation into the text")
        if len(headers) > MAX_COLUMNS:
            problems.append(f"table '{caption}' has {len(headers)} columns; limit is {MAX_COLUMNS}")
        if len(rows) > MAX_ROWS:
            problems.append(f"table '{caption}' has {len(rows)} rows; limit is {MAX_ROWS}")
        if longest > MAX_CELL_CHARS:
            # Name the cell and the number of characters to lose. A run shaved
            # one character off a 63-character cell and stopped there.
            worst = max((str(cell) for row in rows for cell in row), key=len, default="")
            problems.append(f"table '{caption}' has a {longest}-character cell; "
                            f"cut {longest - MAX_CELL_CHARS} characters from "
                            f"'{worst}' to reach {MAX_CELL_CHARS}, or move that "
                            f"column below the table")
    result["table_shapes"] = shape

    # A run gave the property predictor the docking program's elapsed time, a
    # number that is real but belongs to another row. Two measurements agreeing
    # to a tenth of a second is not something the evidence contains, so a
    # duplicated timing across rows means one of them was copied.
    borrowed = []
    for table in all_tables:
        seen = {}
        for row in (table.get("rows") or []):
            label = str(row[0]) if row else "?"
            for value in {m for cell in row for m in SECONDS.findall(str(cell))}:
                if float(value.replace(",", "")) < 1:
                    continue  # Sub-second values round together by chance.
                seen.setdefault(value, []).append(label)
        borrowed += [f"{value}초: {' / '.join(rows_)}"
                     for value, rows_ in seen.items() if len(set(rows_)) > 1]
    misfiled = []
    for table in all_tables:
        for row in (table.get("rows") or []):
            if not row:
                continue
            label, rest = str(row[0]).lower(), " ".join(str(c) for c in row[1:]).lower()
            for library, owners in LIBRARY_OWNERS.items():
                if library in rest and not any(o in label for o in owners):
                    misfiled.append(f"{row[0]}: {library}")
    result["misfiled_libraries"] = misfiled
    if misfiled:
        problems.append("a library is credited to a model that does not use it: "
                        + "; ".join(misfiled))

    result["borrowed_timings"] = borrowed
    if borrowed:
        problems.append("the same elapsed time is claimed for two different "
                        "models: " + "; ".join(borrowed))

    # Judge against the prose: a model named only inside a cited file path was
    # not actually reported on.
    lowered = prose.lower()
    absent = [name for name, aliases in REQUIRED_MODELS.items()
              if not any(alias in lowered for alias in aliases)]
    result["models_absent"] = absent
    if absent:
        problems.append(f"models that were run are missing from the report: {', '.join(absent)}")

    # Bound on ASCII letters rather than \b: a Korean particle counts as a word
    # character, so \bresults\b never matches the usual "Results는".
    leftovers = sorted({word for word in ENGLISH_LEFTOVERS
                        if re.search(rf"(?<![a-z]){word}(?![a-z])", prose.lower())})
    result["english_left_in"] = leftovers
    if leftovers:
        problems.append("English left in the Korean report: " + ", ".join(leftovers))

    # The summary and the opening section both describe the whole screen, and a
    # run restated one in the other almost word for word, costing half a page.
    passages = [("요약", payload.get("summary", ""))]
    passages += [(section.get("heading", "?"), "\n".join(section.get("paragraphs") or []))
                 for section in sections]
    repeats = []
    for index, (name, text_a) in enumerate(passages):
        for other, text_b in passages[index + 1:]:
            if len(text_a) < 80 or len(text_b) < 80:
                continue
            share = overlap(text_a, text_b)
            if share >= REPEAT_LIMIT:
                repeats.append(f"{name} / {other} ({share:.0%})")
    result["repeated_passages"] = repeats
    if repeats:
        problems.append("passages repeat each other almost word for word: "
                        + "; ".join(repeats))

    # "11건 3,599.4초" names the successes, not the twelve records the total
    # actually covers. The docking logs hold both numbers, so check the pair.
    totals = elapsed_totals(root)
    miscounted = []
    for count, value in COUNTED_SECONDS.findall(prose):
        shown = value.replace(",", "")
        decimals = len(shown.partition(".")[2])
        for name, (records, total) in totals.items():
            if f"{total:.{decimals}f}" == shown and int(count) != records:
                miscounted.append(f"{count}건 {value}초 ({name}: {records}건)")
    result["miscounted_totals"] = miscounted
    if miscounted:
        problems.append("a total is credited to the wrong number of records: "
                        + "; ".join(miscounted))

    asides = sorted(set(RECORD_ASIDE.findall(prose)))
    result["record_asides"] = asides
    if asides:
        problems.append("a time carries a bracketed record count; say what it "
                        "covers in the sentence: " + ", ".join(asides))

    misspelt = sorted({m.group(0) for m in CHEMBL_ANY.finditer(prose)
                       if m.group(0) not in ("ChEMBL", "CHEMBL")})
    result["chembl_misspelt"] = misspelt
    if misspelt:
        problems.append("ChEMBL is spelled " + ", ".join(misspelt))

    wrong_words = [f"{bad} (아마 {good})" for bad, good in GARBLED.items()
                   if bad in prose]
    result["garbled_words"] = wrong_words
    if wrong_words:
        problems.append("a word landed where another was meant: "
                        + ", ".join(wrong_words))

    overlong = sorted(set(LONG_DECIMAL.findall(prose)))
    result["unrounded_numbers"] = overlong
    if overlong:
        problems.append(f"numbers carry more than {MAX_DECIMALS} decimals: "
                        + ", ".join(overlong[:4]))

    docx = report_dir / "final.docx"
    result["docx_present"] = docx.exists()
    result["docx_bytes"] = docx.stat().st_size if docx.exists() else 0
    if not docx.exists():
        problems.append("final.docx was not rendered")
    else:
        pages = word_page_count(docx)
        result["pages"] = pages
        if pages is None:
            result["pages_note"] = "Microsoft Word on Windows is required to count pages"
        elif pages > PAGE_LIMIT:
            problems.append(f"the report spans {pages} pages; the limit is {PAGE_LIMIT}")
        elif pages > PAGE_TARGET:
            result["pages_over_target"] = pages - PAGE_TARGET

    # The character budget exists to hold the page count down, so let the page
    # count answer first. A run spent twenty-one passes failing on 3,301
    # characters while sitting at eight pages, which is what the budget is for.
    pages = result.get("pages")
    if body > BODY_CEILING:
        problems.append(f"the body runs to {body} characters; delete "
                        f"{body - BODY_CEILING} characters of prose — "
                        f"{BODY_CEILING} is as long as it goes whatever the page count")
    elif body > MAX_BODY_CHARS and (pages is None or pages > PAGE_TARGET):
        reason = ("the page count could not be measured" if pages is None
                  else f"the report spans {pages} pages, over the {PAGE_TARGET} wanted")
        problems.append(f"the body runs to {body} characters and {reason}; delete "
                        f"{body - MAX_BODY_CHARS} characters of prose, keeping "
                        f"every figure and table")

    return result, problems


def word_page_count(path):
    """Count laid-out pages with installed Word, or return None without it.

    Drives Word through PowerShell rather than a COM binding so that checking a
    run needs nothing installed beyond Word itself.
    """
    if os.name != "nt":
        return None
    command = """$ErrorActionPreference='Stop'
$word=New-Object -ComObject Word.Application
$word.Visible=$false
$word.DisplayAlerts=0
try {
  $doc=$word.Documents.Open($env:SOLAR_DOCX_LAYOUT_PATH,$false,$true)
  try { $doc.Repaginate(); Write-Output ($doc.ComputeStatistics(2)) }
  finally { $doc.Close(0) }
} finally { $word.Quit() }
"""
    try:
        finished = subprocess.run(
            ["powershell", "-NoProfile", "-NonInteractive", "-Command", command],
            env={**os.environ, "SOLAR_DOCX_LAYOUT_PATH": str(path)},
            capture_output=True, timeout=120, check=False)
        if finished.returncode:
            return None
        return int(finished.stdout.strip())
    except (OSError, ValueError, subprocess.SubprocessError):
        return None


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--report-dir", type=Path, default=Path("report"))
    parser.add_argument("--root", type=Path, default=Path("."))
    parser.add_argument("--render", action="store_true",
                        help="render the DOCX from the JSON first, then judge it")
    args = parser.parse_args()

    # The loop lost runs between editing the JSON and judging it: one stopped
    # after an edit without rendering again. With --render it is one command.
    if args.render:
        rendered = subprocess.run(
            [sys.executable, str(Path(__file__).with_name("render_report.py")),
             "--root", str(args.root),
             "--input", str(args.report_dir / "solar_report.json"),
             "--output", str(args.report_dir / "final.docx")],
            capture_output=True, text=True)
        if rendered.returncode != 0:
            print(json.dumps({"verdict": "FAIL", "problems": ["rendering failed"],
                              "render_error": (rendered.stderr or "").strip()[-2000:]},
                             ensure_ascii=False, indent=2))
            print("\n렌더링이 실패했다. JSON을 고치고 다시 실행한다.", file=sys.stderr)
            sys.exit(1)
    result, problems = verify(args.report_dir.resolve(), args.root.resolve())
    result["problems"] = problems
    result["verdict"] = "PASS" if not problems else "FAIL"
    print(json.dumps(result, ensure_ascii=False, indent=2))
    # One run read nine of these and stopped anyway with five problems open.
    # The JSON alone was not enough to say the work was unfinished.
    # To stderr: stdout stays a single JSON document that a caller can parse.
    if problems:
        print(f"\n보고서가 아직 완성되지 않았다. 남은 문제 {len(problems)}건:",
              file=sys.stderr)
        for problem in problems:
            print(f"  - {problem}", file=sys.stderr)
        print("위 문제를 고치고 다시 렌더링한 뒤 이 명령을 다시 실행한다.",
              file=sys.stderr)
    sys.exit(0 if not problems else 1)


if __name__ == "__main__":
    main()
