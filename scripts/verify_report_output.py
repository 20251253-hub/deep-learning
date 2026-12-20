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
    "generative_model": ("REINVENT", "생성 모델", "Mol2Mol"),
}

# Facts the evidence holds and the marking scheme asks for, each of which a run
# had left out: the report was eight pages and said none of this. Unlike
# REQUIRED_TOPICS, every string in a group has to appear, so a passing mention
# of the heading word is not enough.
REQUIRED_EVIDENCE = {
    "결합 잔기": ("SER", "THR", "포켓"),
    "부트스트랩 신뢰구간": ("부트스트랩", "신뢰구간", "5,000"),
    "확장 표본 추출 규칙": ("sha256", "513", "4096"),
    "확장 단계별 수": ("3,576", "3,097", "925", "296"),
    "확장 골격": ("3,260", "498"),
    "자원 제약": ("GPU", "CPU", "코어"),
    "쓰지 않은 모델": ("쓰지 않", "자원"),
    # The brief's fifth item. A generative model takes the selected structures
    # and makes varied ones from them; a run that only mentions the name has
    # not reported the sampling or what came out of it.
    "생성 모델": ("REINVENT", "Mol2Mol", "760"),
    "생성 구조의 신규성": ("375", "281"),
    # The three that went to GNINA, and the finalist they can be read against.
    "생성 구조의 도킹": ("REINVENT_0111", "8.9742", "1.2489"),
    "생성 구조 도킹의 한계": ("3개", "281"),
}

# A cell left as a dash in the column the marking scheme is about. Seven rows
# named a model and two of them said nothing about what the resources cost.
EMPTY_CELL = {"", "-", "–", "—", "n/a", "N/A", "없음", "해당 없음"}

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
    "REINVENT4": ("reinvent",),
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
                     "nanomolar", "median", "compute",
                     # Stage names pasted out of counts.csv into Korean prose:
                     # "Sample 512개에서 Library 512개, Ro5 454개, …".
                     "sample", "library", "finalists", "solubility",
                     "screening",
                     # A run headed a section "확장 Screening".
                     )

# What may stand in Latin letters in a Korean report: the tools, the measures,
# the file names and the chemistry this work actually names. Everything else is
# an English word left where a Korean one belongs. Lower case here; all-capital
# tokens and tokens holding a digit are allowed without being listed.
ALLOWED_LATIN = frozenset("""
chembl pdb smiles rdkit chemprop gnina vina autodock admet ai esol delaney
morgan tanimoto bemis murcko lipinski spearman scikit learn sklearn
mlpregressor randomforestregressor random forest median herg hia hou cyp
logs log mol kcal nm na nadp nap hoh ser thr val leu pro ala ile tyr gly met
asp glu phe trp lys arg his cys asn gln site seed epoch csv json png docx md
readme experiment selection docking report scripts skill repro figures index
model card metrics counts rules scores summary structure features contacts
pilot top pose redock overlay attempts initial coverage scaffold properties
activity validation finalist sha utf id w pic crystal cohort chemreps
expansion explore iih cnnscore crossdock default exhaustiveness modes num
rescore rank rigid oxygen water canonical property pass endpoint
supplementary group gate homo sapiens clogp parent rho scoring
reinvent multinomial temperature prior generated
""".split())

# No evidence file records who wrote any of these, and a report credited
# Chemprop to a person by name. A Korean name before a tool is invented.
INVENTED_AUTHOR = re.compile(
    r"[가-힣]{2,4}의\s*(?=Chemprop|GNINA|Vina|ADMET-AI|RDKit|scikit-learn|chemprop)")

# Raw floats copied straight out of a JSON record read as noise. Every real
# value in the evidence fits inside four decimals.
# Two passages that share this much of their text are saying the same thing twice.
REPEAT_LIMIT = 0.45

# Kana and Han. The report is Korean with Latin and Greek in the names of
# models, residues and units; anything here is a slip.
OTHER_SCRIPTS = re.compile(r"[\u3040-\u309f\u30a0-\u30ff\u4e00-\u9fff]")

MAX_DECIMALS = 4
LONG_DECIMAL = re.compile(rf"\d+\.\d{{{MAX_DECIMALS + 1},}}")

# The number has to start with a digit, or a comma on its own counts as one and
# float() is handed an empty string. And 초 has to be the unit, not the first
# syllable of a word: 초기, 초과 and 초반 all end a number the same way, and the
# skill itself asks for "Vina 초기 시도".
# 초 is the unit, and a particle almost always follows it: 초는, 초다, 초였다,
# 초로. Refusing every Hangul after it, to keep 초기 out, left these checks
# inert on nearly every real sentence — "12건 합계 95.262초는" went unread. Only
# the words that begin with 초 are refused: 초기, 초과, 초반, 초음파.
NOT_SECONDS = r"(?![기과반음])"
SECONDS = re.compile(r"(\d[\d,]*(?:\.\d+)?)\s*초" + NOT_SECONDS)
COUNTED_SECONDS = re.compile(
    r"(\d+)\s*건[^.。]{0,24}?(\d[\d,]*(?:\.\d+)?)\s*초" + NOT_SECONDS)

# A caption says what the reader is looking at. These verbs belong to the
# instructions for writing the report, and a run copied one into a caption.
# Only verbs about the act of writing. "넣지 않았다" and the like describe what
# a figure counts, so they are left out: one run used that about its scaffolds.
# The past tense is here because a run moved the rule into it to get past the
# present-tense list: "소요시간은 기록된 값만 적었다" is still the rule, not a caption.
INSTRUCTION_VERBS = ("적는다", "적지", "적었", "지운다", "지웠", "밝힌다",
                     "해야", "말라")

# For body text, the writing acts alone: a paragraph may quite properly say the
# chemistry 해야 한다. A run pasted "ESOL 행에 Chemprop을 적지 않는다" into one.
BODY_RULES = ("적지 않는다", "적는다", "지운다", "옮겨 적지", "넣지 않는다",
              # Three more leaked in one run, two of them into table cells:
              # "공결정 접촉으로 적을 값은 …", "3,599.4초를 11건으로 나누지 않는다".
              "적을 값은", "나누지 않는다", "기록된 값만 사용",
              # And again, reworded past the list: "인용할 값은 …", "섞어 쓰지
              # 않는다", "수치로 기술한다".
              "인용할 값은", "섞어 쓰지", "수치로 기술한다", "값만 사용한다",
              "값만을 사용", "기록값 그대로",
              # The rule added to stop 841 being used as a midpoint came back
              # as prose: "841건에서 추가적으로 빼면 음수가 되므로 …".
              "음수가 되므로", "중간값이 아니")

# A standing rule about the writing, in the present: "고리 이름은 쓰지 않는다",
# "채택한 실행의 값으로 쓰지 않는다". The verb has to be one of writing: a finding
# may quite properly say a flag 걸리지 않는다 or a contact 보이지 않는다, and both
# were caught when any verb would do. What the run did is past — "쓰지 않았다".
PRESENT_RULE = re.compile(
    r"(?:쓰|적|사용하|나누|섞|인용하|기술하|붙이|넣|옮기|제시하)지\s*않는다")

# No evidence file names a single ring: structure_features.csv holds SMILES and
# counts. Every ring name in a report was read off a SMILES by the model, and it
# read them wrong — a quinoline called a pyridine, a triazolopyridazine called a
# pyrimidine, and a dioxolane in a molecule whose formula has one oxygen.
RING_NAMES = ("피리딘", "피페리딘", "피리미딘", "벤젠", "다이옥솔레인", "디옥솔란",
              "퀴놀린", "피페라진", "티오펜", "이미다졸", "트라이아졸", "트리아졸",
              "피라졸", "퓨란", "푸란", "인돌", "모르폴린", "아제티딘", "피롤리딘",
              "피리다진", "피라진", "옥사졸", "싸이아졸", "티아졸",
              # A run called a spiro cyclobutane a cyclohexane, and a diaryl
              # ether a ring ether, both read off the SMILES and both wrong.
              "사이클로헥산", "시클로헥산", "사이클로펜탄", "사이클로부탄",
              "카복사마이드", "카르복사미드", "고리 에터", "고리 에테르",
              # structure_features.csv counts halogens, not groups: a run read
              # three fluorines off the SMILES and called them three CF3 groups.
              "트리플루오로메틸", "트라이플루오로메틸", "메톡시")

# A full stop or comma with the next word run onto it: "5,000회.MAE 0.537",
# "CNN 자세 점수,세밀한 평가". A Korean syllable has to come first, which leaves
# decimals alone and leaves file names like rules.json and pilot.csv alone too.
RUN_ON = re.compile(r"(?<=[가-힣])[.,](?=[가-힣A-Za-z])")

# Real Korean words that landed in place of the intended term, so no spelling
# check would object. This is the short list of ones actually seen, not a
# general vocabulary: "경전" (scripture) stood for 규칙 in "Lipinski 규칙", and
# "판관" (magistrate) for 판정. Neither has any business in this report.
GARBLED = {"경전": "규칙", "판관": "판정", "매립": "임베딩",
           # A run wrote 입체화 학교 for 입체화학, and 도서관 for the compound
           # library. The activity endpoint is pIC50, a continuous value scored
           # by MAE, so the forest that predicts it is a regressor.
           "입체화 학교": "입체화학", "도서관": "라이브러리",
           # Chemprop is software, not a collection of compounds.
           "화합물집": "라이브러리", "화학블": "화합물",
           # 11β-HSD1 makes cortisol from cortisone. It is 11β-HSD2 that
           # inactivates cortisol, and a run had the direction backwards.
           "코르티솔을 불활성화": "코르티손에서 코르티솔을 재생",
           "코티솔을 불활성화": "코티손에서 코티솔을 재생",
           # The co-crystal is 공결정; 공결절 is a lymph node. Three times in
           # one report. The other two are a particle and a missing space.
           "공결절": "공결정", "출력값는": "출력값은", "사전에등록": "사전에 등록",
           "RandomForestClassifier": "RandomForestRegressor"}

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
# The report needs a table for each thing it has to establish: the models and
# what they cost, the finalists' predictions, their structures, the contacts
# they make in the pocket, the ADMET sensitivity, and the expansion funnel.
MIN_TABLES = 8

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
# The budget used to push the other way: a target of eight pages, and a message
# telling the writer how many characters of prose to delete. It was holding the
# report at eight pages by leaving things out — a quarter of the marks ride on
# how many models were used and why, and on expanding the search, and both were
# being covered in a paragraph. Twenty pages is the ceiling the assignment sets;
# below it, length is the content's business. What is held now is the floor.
MIN_BODY_CHARS = 8000
MIN_SECTION_CHARS = 500
PAGE_LIMIT = 20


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


def known_identifiers(root):
    """Every ChEMBL identifier that appears anywhere in the evidence.

    experiment/repro/ is left out on purpose. It logs what each generation run
    did, and the log of the run that invented CHEMBL5027135 names that very
    string — which made the record of the defect into a licence for it. Run
    logs are not chemical evidence.
    """
    found = set()
    for path in (root / "experiment").rglob("*"):
        if "repro" in path.parts:
            continue
        if path.suffix.lower() not in (".csv", ".json") or not path.is_file():
            continue
        try:
            found.update(re.findall(r"CHEMBL\d+",
                                    path.read_text(encoding="utf-8", errors="ignore")))
        except OSError:
            continue
    return found


def pose_gate_passers(root):
    """Docked compounds that cleared the pose criteria, read from the scores."""
    path = root / "experiment" / "docking" / "scores.csv"
    passed = []
    try:
        for row in csv.DictReader(path.open(encoding="utf-8-sig")):
            if row.get("status") != "success":
                continue
            if float(row["affinity"]) < 0 and float(row["cnn_pose_score"]) >= 0.5:
                passed.append(row["id"])
    except (OSError, KeyError, ValueError, TypeError):
        return []
    return passed


def pilot_slots(root):
    """The pilot's priority and exploration slots, as rules.json fixed them."""
    try:
        rules = json.loads((root / "experiment" / "selection" / "rules.json")
                           .read_text(encoding="utf-8"))
        pilot = rules["pilot"]
        return str(pilot["priority_slots"]), str(pilot["exploration_slots"])
    except (OSError, KeyError, ValueError):
        return None


def redocked_nn1_distances(root):
    """Contact distances of the redocked NN1 pose, which are not the crystal's.

    top_pose_contacts.csv holds both: NN1_crystal is the observed pose and NN1
    is the redocked one. A report put the redocked numbers in rows it labelled
    as the crystal contact, where the evidence has 2.743 and 3.035.
    """
    path = root / "experiment" / "docking" / "top_pose_contacts.csv"
    crystal, docked = set(), set()
    try:
        for row in csv.DictReader(path.open(encoding="utf-8-sig")):
            distance = str(row["min_heavy_distance_A"])
            if row["id"] == "NN1_crystal":
                crystal.add(distance)
            elif row["id"] == "NN1":
                docked.add(distance)
    except (OSError, KeyError):
        return set()
    return docked - crystal


def pose_gate_failures(root):
    """Docked compounds that missed the pose criteria, read from the scores.

    A report named the one compound with a positive affinity and said it had
    passed. It is the single compound between the eleven that docked and the
    ten the report counts, so the claim contradicts its own tally.
    """
    path = root / "experiment" / "docking" / "scores.csv"
    failures = []
    try:
        for row in csv.DictReader(path.open(encoding="utf-8-sig")):
            if row.get("status") != "success":
                continue
            if float(row["affinity"]) >= 0 or float(row["cnn_pose_score"]) < 0.5:
                failures.append(row["id"])
    except (OSError, KeyError, ValueError, TypeError):
        return []
    return failures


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
            # A caption carried "고리 이름은 쓰지 않는다", whose verb is in no
            # list. Any standing rule in a caption is one too many.
            if not found and PRESENT_RULE.search(caption):
                found = ["~지 않는다"]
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
        problems.append(f"the report has {len(all_tables)} table(s); it needs at "
                        f"least {MIN_TABLES} — the models and their cost, the "
                        f"finalists' predictions, their structures, the contacts "
                        f"in the pocket, the ADMET scenarios, the expansion funnel, "
                        f"what the generative model produced, how the three "
                        f"generated structures docked")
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

    # No activity was measured for the finalists; that absence is the report's
    # largest stated uncertainty. A run captioned a table of predicted pIC50,
    # logS, hERG and docking scores as a comparison with 실험값.
    claimed = [table.get("caption", "")[:40] for table in all_tables
               if any(word in (table.get("caption") or "")
                      for word in ("실험값", "실측", "측정값"))]
    result["measured_values_claimed"] = claimed
    if claimed:
        problems.append("a caption says the table holds measured values, but "
                        "nothing was measured for the finalists: "
                        + "; ".join(claimed))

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
    # The list above names the words already seen, and so misses every word not
    # yet seen: one report carried extrapol, translate, Operational, ranking,
    # backfill and IDs, none of them on it. Turn it around and allow only what
    # belongs — the tools, measures, identifiers and residues this work names.
    # An all-capital token (SER, GNINA, CPU) and one holding a digit (O18, 2ILT,
    # pIC50, w13) are let through; anything else has to be on the list.
    # A SMILES breaks into pieces that read as words — COc, Cc, ccc — so take
    # the SMILES out first: a long run of chemistry characters holding both a
    # digit and a bracket or bond. "보충(backfill)" has no digit and stays.
    without_smiles = re.sub(r"(?=[A-Za-z0-9@=#()\[\]+\\/-]{8,})"
                            r"(?=[^\s]*\d)(?=[^\s]*[=()\[\]@#])"
                            r"[A-Za-z0-9@=#()\[\]+\\/-]+", " ", prose)
    unexpected = sorted({word for word in re.findall(r"[A-Za-z]+", without_smiles)
                         if len(word) >= 3 and not word.isupper()
                         and re.search(r"[aeiouAEIOU]", word)
                         # A SHA-256 is written out in places: 4e38f22e…dcbe.
                         and not re.fullmatch(r"[a-f]+", word)
                         and word.lower() not in ALLOWED_LATIN})
    result["english_left_in"] = leftovers + [w for w in unexpected
                                             if w.lower() not in leftovers]
    if leftovers or unexpected:
        shown = ", ".join(leftovers + unexpected[:6])
        problems.append("English left in the Korean report: " + shown)

    # A committed report carried いずれか in three rows of a table, among 참조,
    # hERG and 저흡수도. The English check reads Latin letters and saw nothing.
    invented = sorted({match.group(0) + text[match.end():match.end() + 12].split()[0]
                       for match in INVENTED_AUTHOR.finditer(text)})
    result["invented_author"] = invented
    if invented:
        problems.append("a tool is credited to a person the evidence never "
                        "names: " + ", ".join(invented))

    # A run copied a line of this skill's own instructions into a paragraph:
    # "ESOL 행에 Chemprop을 적지 않는다." The caption check reads captions only.
    preaching = []
    for section in sections:
        for paragraph in (section.get("paragraphs") or []):
            for sentence in re.split(r"(?<=다[.])\s*", paragraph):
                # Writing acts only. INSTRUCTION_VERBS carries 해야, which a
                # sentence about what the chemistry needs uses quite properly.
                if any(verb in sentence for verb in BODY_RULES):
                    preaching.append(sentence.strip()[:48])
                # Chasing each wording one at a time was losing: every rule
                # added to the skill came back reworded. A report says what was
                # done, in the past — "쓰지 않았다". The present "쓰지 않는다" is
                # a standing rule, and in four places it was one of this skill's.
                elif PRESENT_RULE.search(sentence):
                    preaching.append(sentence.strip()[:48])
    result["writing_rules_in_body"] = preaching
    if preaching:
        problems.append("a writing rule from the skill was copied into the "
                        "report: " + "; ".join(preaching[:3]))

    rings = sorted({name for name in RING_NAMES if name in text})
    result["ring_names"] = rings
    if rings:
        problems.append("rings are named, and no evidence file names one: "
                        + ", ".join(rings) + " — give the counts and the SMILES")

    run_on = sorted({text[max(0, m.start() - 6):m.start() + 6]
                     for m in RUN_ON.finditer(text)})
    result["run_on"] = run_on
    if run_on:
        problems.append("a full stop or comma has the next word run onto it: "
                        + "; ".join(run_on[:4]))

    # rules.json preregisters the pilot as eight priority slots and four for
    # exploration. A run gave it six and six, which is the expansion cohort's.
    slots = pilot_slots(root)
    if slots:
        for match in re.finditer(r"우선순위\D{0,8}(\d+)\D{0,24}?탐색\D{0,8}(\d+)", text):
            near = text[max(0, match.start() - 80):match.end() + 80]
            pair = (match.group(1), match.group(2))
            if "파일럿" in near and pair != slots:
                problems.append(f"the pilot is said to be {pair[0]} priority and "
                                f"{pair[1]} exploration; rules.json preregisters "
                                f"{slots[0]} and {slots[1]} — {pair} is the "
                                f"expansion cohort's split")
                break

    # A run said three compounds were left out because their affinity was
    # positive or they were never in the pilot. All three are in the pilot and
    # all three cleared the gate; the final three were chosen by rank.
    for compound in pose_gate_passers(root):
        for spot in (m.end() for m in re.finditer(re.escape(compound), text)):
            if "양수" in text[spot:spot + 90]:
                problems.append(f"{compound} cleared the pose criteria with a "
                                f"negative affinity; the report says its "
                                f"affinity is positive")
                break
        else:
            continue
        break

    # A run listed the expansion arm as CHEMBL5027135 and CHEMBL92978, where
    # the evidence holds CHEMBL5027355 and CHEMBL9298. A grader can look an
    # identifier up, so every one in the report has to be in the evidence.
    known = known_identifiers(root)
    if known:
        invented_ids = sorted({cid for cid in re.findall(r"CHEMBL\d+", text)
                               if cid not in known})
        result["identifiers_not_in_evidence"] = invented_ids
        if invented_ids:
            problems.append("identifiers appear that no evidence file holds: "
                            + ", ".join(invented_ids[:6]))

    # Numbers are written in digits everywhere else; one run spelled 3,584 out
    # in Korean words, in a table cell as well as in the prose.
    # 삼천오백팔십사. One syllable may stand before 천, so a count of digits
    # before it caught nothing; length and a 천 or 만 inside it are enough.
    spelled = [run for run in re.findall(r"[일이삼사오육칠팔구십백천만]{4,}", text)
               if "천" in run or "만" in run]
    if spelled:
        problems.append("a count is spelled out in words where every other "
                        "number is in digits: " + ", ".join(sorted(set(spelled))[:3]))

    # CHEMBL5313816 docked. It is one of the eleven successes and missed only
    # the pose criteria, and a run that said so correctly in one section took
    # it out of the eleven in another.
    for match in re.finditer(r"CHEMBL5313816(.{0,60})", prose, re.S):
        tail = match.group(1)
        if "11건" in tail and ("제외" in tail or "빠" in tail):
            problems.append("CHEMBL5313816 is one of the eleven that docked; "
                            "it was the pose criteria it missed, not the "
                            "docking")
            break

    # 841 records survive every exclusion; a run put it in the middle and went
    # on subtracting 3,445 more from it, which cannot reach the 817 it then
    # claimed. Where the paragraph names all three, 841 has to come last.
    for paragraph in prose.split("\n"):
        if "6,441" in paragraph and "841" in paragraph and "2,703" in paragraph:
            if paragraph.index("841건") < paragraph.index("2,703"):
                problems.append("841 records are left before the exclusions "
                                "that produce them are subtracted; 841 is what "
                                "remains after every exclusion, and 817 is the "
                                "unique parents drawn from it")
            break

    # 84 compounds cleared both expansion conditions; 810 novel scaffolds came
    # from the whole cohort. A run drew the 810 out of the 84.
    for sentence in re.split(r"(?<=다[.])\s*", prose):
        if "84" in sentence and "810" in sentence:
            problems.append("84 and 810 are put in one sentence as if the "
                            "scaffolds came from those compounds: they count "
                            "different things — " + sentence.strip()[:52])
            break

    # Sampling asked for 1,200, REINVENT dropped 437 invalid and wrote 763,
    # and 3 of those repeated a seed, leaving 760. A run folded the two
    # subtractions into one sentence — "유효 763개 중 무효 437개를 걸러 760개"
    # — which subtracts 437 from 763 and still arrives at 760.
    for sentence in re.split(r"(?<=다[.])\s*", prose):
        if "437" in sentence and "760" in sentence:
            problems.append("437 and 760 are put in one sentence; the invalid "
                            "ones were dropped before the 763 were written, and "
                            "the three seeds after — " + sentence.strip()[:52])
            break

    # The same run labelled 760 as the count before the seeds came out of it,
    # in a table cell rather than the prose. Fixing the sentence and leaving
    # the table is the failure this whole checker exists to stop, so this one
    # reads the tables too; the window is tight enough not to catch anything
    # else that happens to mention a subtraction.
    for match in re.finditer(r"760(.{0,40})", text, re.S):
        if "제외 전" in match.group(1) or "빼기 전" in match.group(1):
            problems.append("760 is called the count before the seed repeats "
                            "were removed; it is the count after them")
            break

    # num_modes is 5: GNINA returns five poses of one ligand. A run wrote that
    # it "generated five structures", which is what REINVENT did, not GNINA.
    # The skill said so and the run kept the sentence: a rule the checker does
    # not enforce is a rule the writer only has to read.
    for sentence in re.split(r"(?<=다[.])\s*", text):
        if "GNINA" in sentence and re.search(r"\d+\s*개\s*구조를\s*(?:생성|만들)", sentence):
            problems.append("GNINA is said to have generated structures; "
                            "num_modes 5 is five poses of one ligand, and the "
                            "only model that made structures is REINVENT")
            break

    # The table of generation counts dropped the row everything else rests on.
    # The prose and the figure caption both cite 760; a reader who looks only
    # at the table sees 763 and then scaffold counts, with no step between.
    for table in all_tables:
        caption = str(table.get("caption") or "")
        if "REINVENT" not in caption and "생성" not in caption:
            continue
        cells = [str(cell) for row in (table.get("rows") or []) for cell in row]
        if not any("760" in cell for cell in cells):
            problems.append("the table of generation counts has no row for the "
                            "760 structures that were kept, though the text and "
                            "the figure caption both rest on that number")
        break

    # The generated structures were docked after all. Until they were, the
    # skill told the report to call that a limitation, and the sentence is
    # exactly the kind a later run copies forward from an earlier draft.
    for sentence in re.split(r"(?<=다[.])\s*", text):
        if "생성" not in sentence and "REINVENT" not in sentence:
            continue
        if re.search(r"도킹(?:을|은|도|하지)?\s*(?:하지\s*않|안\s*했|없이|못\s*했)", sentence):
            problems.append("the report says the generated structures were not "
                            "docked; three of them were — " + sentence.strip()[:52])
            break

    # NN1 appears twice in the contacts: the crystal pose and the redocked one.
    # A run put the redocked distances in rows labelled as the crystal.
    docked = redocked_nn1_distances(root)
    for spot in (m.start() for m in re.finditer("공결정", text)):
        window = text[max(0, spot - 60):spot + 60]
        wrong = sorted(d for d in docked if d in window)
        if wrong:
            problems.append("distances from the redocked NN1 pose are labelled "
                            "as the crystal contact: " + ", ".join(wrong)
                            + " — the crystal row is NN1_crystal")
            break

    # summary.json puts 84 compounds past both the similarity and the property
    # conditions. A run wrote 81, and naming 84 as a required string was no use
    # because the report says 84 elsewhere, of a solubility threshold.
    both = re.search(r"296[^.]{0,60}?(\d+)\s*개", text)
    if both and both.group(1) != "84":
        problems.append(f"{both.group(1)} compounds are said to clear both the "
                        f"similarity and the property conditions; "
                        f"similarity_at_least_0_30_and_property_pass is 84")

    # The compound with a positive affinity is the one between the eleven that
    # docked and the ten that cleared the pose criteria. A run said it passed.
    for compound in pose_gate_failures(root):
        for spot in (m.end() for m in re.finditer(re.escape(compound), text)):
            window = text[spot:spot + 70]
            if "통과" in window and "못" not in window and "않" not in window:
                problems.append(f"{compound} did not clear the pose criteria — "
                                f"its affinity is positive, and it is the one "
                                f"compound between the 11 that docked and the 10 "
                                f"that passed; the report says it passed")
                break

    foreign = sorted(set(OTHER_SCRIPTS.findall(text)))
    result["not_korean_script"] = foreign
    if foreign:
        problems.append("characters that are not Korean, Latin or Greek: "
                        + " ".join(foreign) + " — write these in Korean")

    # The summary's first sentence and section 5's were the same sentence, word
    # for word. The passage check compares whole sections at 45% of their
    # twelve-grams, so one shared sentence sits well under it.
    seen, repeats = {}, []
    written = [("요약", payload.get("summary", ""))]
    written += [(s.get("heading", "?"), "\n".join(s.get("paragraphs") or []))
                for s in sections]
    for name, passage in written:
        for sentence in re.split(r"(?<=다[.])\s*", passage):
            sentence = sentence.strip()
            if len(sentence) < 25:
                continue
            if sentence in seen and seen[sentence] != name:
                repeats.append(f"{seen[sentence]}와 {name}: {sentence[:40]}")
            else:
                seen[sentence] = name
    result["sentences_repeated"] = repeats
    if repeats:
        problems.append("the same sentence appears twice; rewrite one of them: "
                        + "; ".join(repeats[:3]))

    # Each group is a thing the evidence records and the marking scheme asks
    # about. Every string in a group has to be there, so naming the heading is
    # not enough: the numbers and the residues have to be on the page.
    thin = {}
    for name, needles in REQUIRED_EVIDENCE.items():
        absent = [n for n in needles if n.lower() not in text.lower()]
        if absent:
            thin[name] = absent
    result["evidence_not_covered"] = thin
    for name, absent in thin.items():
        problems.append(f"{name} is not covered; the report never says "
                        + ", ".join(absent))

    for section in sections:
        chars = sum(len(p) for p in (section.get("paragraphs") or []))
        if chars < MIN_SECTION_CHARS:
            problems.append(f"section '{section.get('heading', '?')[:28]}' explains "
                            f"itself in {chars} characters; give it at least "
                            f"{MIN_SECTION_CHARS}")

    # Two of seven model rows left the resource column a dash, which is the
    # column the marking scheme is about.
    for table in all_tables:
        headers = [str(h) for h in (table.get("headers") or [])]
        if not any("모델" in h for h in headers):
            continue
        for index, header in enumerate(headers):
            if "자원" not in header and "제약" not in header:
                continue
            for row in (table.get("rows") or []):
                if index < len(row) and str(row[index]).strip() in EMPTY_CELL:
                    problems.append(f"the model table leaves '{header}' empty for "
                                    f"'{str(row[0])[:24]}'; say what it cost to run "
                                    f"and what was given up")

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

    # The check above only catches a real total given the wrong count. A run
    # wrote "12건 합계 95.262초" of Vina, whose twelve rows come to 89.743; the
    # count was right and the total was from nowhere. Only 합계 is checked, so
    # "12건 중 1건이 10.951초" — a single record — is left alone.
    invented_total = []
    for match in re.finditer(r"(\d+)\s*건\s*합계[^.。]{0,12}?"
                             r"(\d[\d,]*(?:\.\d+)?)\s*초" + NOT_SECONDS, prose):
        count, shown = match.group(1), match.group(2).replace(",", "")
        decimals = len(shown.partition(".")[2])
        matching = [name for name, (records, total) in totals.items()
                    if int(count) == records and f"{total:.{decimals}f}" == shown]
        if totals and not matching and any(int(count) == records
                                           for records, _ in totals.values()):
            known = ", ".join(f"{name} {total:.3f}초"
                              for name, (_, total) in sorted(totals.items()))
            invented_total.append(f"{count}건 합계 {match.group(2)}초 (기록: {known})")
    result["invented_totals"] = invented_total
    if invented_total:
        problems.append("a total matches no log: " + "; ".join(invented_total))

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

    if body < MIN_BODY_CHARS:
        problems.append(f"the body runs to only {body} characters; explain "
                        f"{MIN_BODY_CHARS - body} characters further, taking the "
                        f"topics the evidence covers and the report does not")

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
