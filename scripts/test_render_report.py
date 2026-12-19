"""Regression tests for the DOCX renderer's fixed layout requirements.

Run from the repository root with the Pillow environment:
    python scripts/test_render_report.py
"""
import json
import re
import sys
import tempfile
import zipfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from render_report import column_widths, render

TOTAL = 9450


def check(condition, message):
    if not condition:
        raise AssertionError(message)


def test_columns_follow_content():
    headers = ["ID", "모델", "왜 그 모델을 골랐고 어떤 자원 제약 때문에 무엇을 포기했는지"]
    rows = [["G1", "RF", "검증 MAE가 가장 낮아 채택했다. CPU에서 1초 안에 학습이 끝난다."],
            ["G2", "D-MPNN", "같은 분할에서 검증 MAE가 더 높아 채택하지 않았다."]]
    widths = column_widths(headers, rows)
    check(sum(widths) == TOTAL, f"columns must fill the table width: {sum(widths)}")
    check(widths[0] < widths[2] and widths[1] < widths[2],
          f"short columns must stay narrower than a sentence column: {widths}")
    check(widths[2] > TOTAL // 3, f"the sentence column must gain over equal division: {widths}")


def test_one_long_cell_does_not_dominate():
    rows = [["x", "y"], ["x", "y"], ["x", "y" * 400]]
    widths = column_widths(["a", "b"], rows)
    check(sum(widths) == TOTAL, f"columns must fill the table width: {sum(widths)}")
    check(abs(widths[0] - widths[1]) < 1200,
          f"a single long cell must not drag its column out: {widths}")


def test_no_column_collapses():
    headers = [f"c{i}" for i in range(8)]
    rows = [["짧음"] * 7 + ["문장이 긴 칸이다. " * 12]]
    widths = column_widths(headers, rows)
    check(sum(widths) == TOTAL, f"columns must fill the table width: {sum(widths)}")
    check(min(widths) >= 620, f"no column may collapse: {widths}")


def test_many_columns_stay_valid():
    headers = [f"c{i}" for i in range(40)]
    widths = column_widths(headers, [["v"] * 40])
    check(sum(widths) == TOTAL, f"columns must fill the table width: {sum(widths)}")
    check(all(w > 0 for w in widths), f"every column needs a positive width: {widths}")


def test_document_keeps_11pt_and_carries_widths():
    headers = ["ID", "설명이 들어가는 넓은 열이다"]
    rows = [["G1", "이 칸은 문장을 담는다. 그래서 더 넓어야 한다."]]
    payload = {"title": "레이아웃 점검", "summary": "렌더러 고정 요구사항을 확인한다.",
               "sections": [{"heading": "표", "paragraphs": ["본문."],
                             "tables": [{"caption": "표", "headers": headers, "rows": rows}]}]}
    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp) / "layout.docx"
        result = render(payload, Path(tmp).resolve(), out.resolve())
        check(result["body_pt"] == 11, f"body text must stay 11 pt: {result}")
        document = zipfile.ZipFile(out).read("word/document.xml").decode("utf-8")
        check('<w:sz w:val="22"/>' in zipfile.ZipFile(out).read("word/styles.xml").decode("utf-8"),
              "the default style must be 11 pt (22 half-points)")
        grid = [int(w) for w in re.findall(r'<w:gridCol w:w="(\d+)"/>', document)]
        check(grid == column_widths(headers, rows), f"the grid must carry the computed widths: {grid}")
        check(len(set(grid)) > 1, f"the table must not fall back to equal columns: {grid}")


def main():
    tests = [value for name, value in sorted(globals().items()) if name.startswith("test_")]
    for test in tests:
        test()
        print(f"PASS {test.__name__}")
    print(f"{len(tests)} passed")


if __name__ == "__main__":
    main()
