"""Tests for the report checker the skill runs to decide a report is done.

Run from the repository root:
    python scripts/test_verify_report_output.py

The generation loop stops when this checker reports PASS, so a checker that
silently stops catching something would let a bad report through.
"""
import copy
import json
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import verify_report_output as checker

ROOT = Path(__file__).resolve().parent.parent


def registered_figures():
    """The figures the report is expected to carry, as the index lists them."""
    index = ROOT / "experiment" / "figures" / "index.json"
    return [entry["file"] for entry in json.loads(index.read_text(encoding="utf-8"))]


def filler(seed, length=1600):
    """Prose of a given length that is distinct per section.

    Sections have a floor now, so the fixture has to clear it; the seed keeps
    the passages from reading as repeats of one another.
    """
    sentence = f"{seed}에 대해 근거 파일에서 확인한 내용을 여기에 설명한다. "
    # Whole sentences only: the repeated-sentence check splits on 다., and a
    # passage cut mid-sentence would glue the tail onto whatever follows it.
    return (sentence * (length // len(sentence) + 1)).strip()


def good_report():
    """A report that satisfies the contract, used as the base for each case."""
    return {
        "title": "사람 11β-HSD1 가상 스크리닝 보고서",
        "summary": "ChEMBL 표본에서 후보를 추렸다.",
        "sections": [
            {"heading": "질병과 표적 선정",
             "paragraphs": [filler("질병과 표적")],
             "sources": ["experiment/target_review/comparison.csv"]},
            {"heading": "모델과 자원 선택",
             "paragraphs": ["Random forest와 D-MPNN을 비교했다. 용해도는 ESOL MLP, "
                            "위험 표시는 ADMET-AI, 도킹은 GNINA로 했고 Vina는 비교만 했다. "
                            "GPU 없이 CPU 4코어로 돌렸고, 자원이 모자라 쓰지 않은 모델도 적었다. "
                            "부트스트랩 5,000회 신뢰구간으로 기준선과의 차이를 확인했다.",
                            filler("모델과 자원")],
             "tables": [{"caption": "모델 선정 근거",
                         "headers": ["모델", "용도", "자원 제약"],
                         "rows": [["Random forest", "활성 예측", "CPU 0.99초"],
                                  ["GNINA", "도킹", "CPU 4코어"]],
                         "sources": ["experiment/activity/metrics.csv"]}]},
            {"heading": "최종 후보 구조",
             "paragraphs": ["CHEMBL4909099의 골격을 설명한다.", filler("후보 구조")],
             "tables": [{"caption": "최종 후보 3개의 예측값",
                         "headers": ["ID", "예측 pIC50"],
                         "rows": [["CHEMBL4909099", "7.70"]],
                         "sources": ["experiment/selection/finalists.csv"]},
                        {"caption": "후보 구조 특징",
                         "headers": ["ID", "고리"],
                         "rows": [["CHEMBL4909099", "4"]],
                         "sources": ["experiment/selection/structure_features.csv"]},
                        {"caption": "ADMET 민감도 시나리오",
                         "headers": ["시나리오", "남은 수"],
                         "rows": [["hERG 0.5 이상", "82"]],
                         "sources": ["experiment/properties/admet_sensitivity.csv"]}],
             "figures": [{"path": path, "caption": f"근거 그림 {number}",
                          "sources": ["experiment/selection/finalists.csv"]}
                         for number, path in enumerate(registered_figures(), 1)]},
            {"heading": "포켓 접촉",
             "paragraphs": ["NN1은 SER170과 THR124에 닿는다. 포켓 안쪽 THR222도 함께 본다.",
                            filler("포켓 접촉")],
             "tables": [{"caption": "접촉 잔기",
                         "headers": ["ID", "잔기"],
                         "rows": [["CHEMBL4909099", "SER170"]],
                         "sources": ["experiment/docking/top_pose_contacts.csv"]}]},
            {"heading": "탐색 범위 확장",
             "paragraphs": ["sha256 순서로 513위부터 4096위까지 받았다. "
                            "표본 3,576개에서 Ro5 통과 3,097개, 용해도까지 925개가 남았다. "
                            "유사도 0.30 이상은 296개, 성질까지 통과한 것은 84개다. "
                            "기본 498개 골격에 신규 3,260개가 더해졌다.",
                            filler("탐색 범위 확장")],
             "tables": [{"caption": "확장 단계",
                         "headers": ["단계", "수"],
                         "rows": [["전처리 통과", "3,576"]],
                         "sources": ["experiment/expansion/summary.json"]}]},
            {"heading": "생성 모델로 넓힌 화학 공간",
             "paragraphs": ["REINVENT4의 Mol2Mol 생성 모델에 최종 후보 3개를 씨앗으로 넣었다. "
                            "유효 구조에서 씨앗과 같은 것을 빼고 760개가 남았다. "
                            "기본 표본에 없던 신규 골격은 375개이고, "
                            "그중 물성까지 통과한 것은 281개다.",
                            filler("생성 모델")],
             "tables": [{"caption": "생성 구조 단계",
                         "headers": ["단계", "수"],
                         "rows": [["유효하고 새로운 구조", "760"]],
                         "sources": ["experiment/reinvent/summary.json"]}]},
            {"heading": "생성 구조의 도킹",
             "paragraphs": ["281개 중 상위 3개를 선별과 같은 설정으로 도킹했다. "
                            "이 배치의 NN1 재도킹 RMSD는 1.2489Å이었다. "
                            "REINVENT_0111은 −8.9742 kcal/mol을 받았다. "
                            "예측을 본 뒤 고른 추림이다.",
                            filler("생성 구조 도킹")],
             "tables": [{"caption": "생성 구조 도킹 결과",
                         "headers": ["ID", "친화도"],
                         "rows": [["REINVENT_0111", "-8.9742"]],
                         "sources": ["experiment/reinvent/docking_summary.json"]}]},
        ],
    }


def model_table(payload):
    return payload["sections"][1]["tables"][0]


def run(payload, pages=7):
    """Check one report, with the page count stubbed so Word is not needed."""
    saved = checker.word_page_count
    checker.word_page_count = lambda path: pages
    try:
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp)
            (out / "solar_report.json").write_text(
                json.dumps(payload, ensure_ascii=False), encoding="utf-8")
            (out / "final.docx").write_bytes(b"stub")
            return checker.verify(out, ROOT)
    finally:
        checker.word_page_count = saved


def check(condition, message):
    if not condition:
        raise AssertionError(message)


def fails_with(payload, fragment, pages=7):
    _, problems = run(payload, pages)
    check(any(fragment in problem for problem in problems),
          f"expected a problem mentioning {fragment!r}, got {problems}")


def test_a_complete_report_passes():
    result, problems = run(good_report())
    check(problems == [], f"the reference report should pass, got {problems}")
    check(result["pages"] == 7, f"page count should be reported: {result}")


def test_missing_model_is_caught():
    payload = good_report()
    section = payload["sections"][1]
    section["paragraphs"] = ["Random forest와 D-MPNN을 비교했고 GNINA로 도킹했다."]
    fails_with(payload, "ESOL MLP")


def test_a_thin_report_is_caught():
    """The budget used to push the other way, and held the report at eight pages
    by leaving out the things a quarter of the marks ride on."""
    payload = good_report()
    payload["sections"][0]["paragraphs"] = ["가" * 200]
    fails_with(payload, "explain")


def test_wide_table_is_caught():
    payload = good_report()
    table = payload["sections"][1]["tables"][0]
    table["headers"] = [f"c{i}" for i in range(checker.MAX_COLUMNS + 1)]
    table["rows"] = [["v"] * (checker.MAX_COLUMNS + 1)]
    fails_with(payload, "columns")


def test_paragraph_shaped_cell_is_caught():
    payload = good_report()
    payload["sections"][1]["tables"][0]["rows"][0][1] = "가" * (checker.MAX_CELL_CHARS + 1)
    fails_with(payload, "character cell")


def test_caption_grown_into_a_paragraph_is_caught():
    payload = good_report()
    payload["sections"][2]["figures"][0]["caption"] = "가" * (checker.MAX_CAPTION_CHARS + 1)
    fails_with(payload, "caption")


def test_question_to_the_reader_is_caught():
    payload = good_report()
    payload["sections"][0]["paragraphs"].append("어떤 방향으로 작성할까요?")
    fails_with(payload, "question")


def test_dropping_a_registered_figure_is_caught():
    """Shortening the report must not come out of the figures."""
    payload = good_report()
    payload["sections"][2]["figures"] = []
    fails_with(payload, "left out of the report")


def test_unregistered_figure_is_caught():
    payload = good_report()
    payload["sections"][2]["figures"][0]["path"] = "experiment/figures/invented.png"
    fails_with(payload, "index.json")


def test_page_limit_is_enforced():
    fails_with(good_report(), "pages", pages=checker.PAGE_LIMIT + 1)


def test_raw_float_copied_from_a_record_is_caught():
    """A value pasted straight out of JSON keeps sixteen decimals."""
    payload = good_report()
    payload["sections"][1]["tables"][0]["rows"][0][1] = "0.9896398999844678초"
    fails_with(payload, "decimals")


def test_a_caption_quoting_a_writing_rule_is_caught():
    """A run captioned its model table with the rule it had just followed."""
    payload = good_report()
    model_table(payload)["caption"] = ("사용한 모델과 선정 근거. 소요시간은 해당 "
                                       "모델에 대해 기록된 값만 적는다.")
    fails_with(payload, "repeats a writing rule")


def test_a_figure_placed_twice_is_caught():
    """Two runs passed with eight figures drawn from seven files."""
    payload = good_report()
    figures = payload["sections"][2]["figures"]
    figures.append(dict(figures[0]))
    fails_with(payload, "placed more than once")


def test_a_bracketed_record_count_after_a_time_is_caught():
    """The skill forbids "(기록 1건)"; three runs wrote it anyway."""
    payload = good_report()
    model_table(payload)["rows"][0][-1] = "CPU 학습 0.99초(1건)"
    fails_with(payload, "bracketed record count")


def test_chembl_spelled_wrong_is_caught():
    payload = good_report()
    payload["summary"] = "ChemBl ID로 후보를 연결한다."
    fails_with(payload, "ChEMBL is spelled")


def test_both_right_spellings_of_chembl_pass():
    payload = good_report()
    payload["summary"] = "ChEMBL 37에서 CHEMBL4235를 표적으로 골랐다."
    _, problems = run(payload)
    check(not any("spelled" in problem for problem in problems),
          f"the database and an identifier must both pass: {problems}")


def test_a_long_report_passes_while_it_is_inside_the_limit():
    """Length is the content's business below the twenty pages the assignment
    sets. A fuller report must not be told to cut itself back."""
    payload = good_report()
    payload["sections"][0]["paragraphs"] = ["가" * 14000]
    _, problems = run(payload, pages=16)
    check(not any("characters" in problem and "delete" in problem
                  for problem in problems),
          f"a report inside the page limit must not be cut: {problems}")


def test_a_section_covered_in_one_paragraph_is_caught():
    """The expansion arm is worth marks and got 276 characters."""
    payload = good_report()
    payload["sections"][-1]["paragraphs"] = ["가" * 100]
    fails_with(payload, "characters; give it at least")


def test_japanese_in_a_table_is_caught():
    """A committed report carried いずれか in three rows, among 참조 and hERG."""
    payload = good_report()
    payload["sections"][2]["tables"][0]["rows"][0][0] = "いずれか"
    fails_with(payload, "not Korean")


def test_a_sentence_used_twice_is_caught():
    """The summary's first sentence and section five's were the same sentence."""
    payload = good_report()
    twice = "가장 큰 불확실성은 사람 11β-HSD1 효소 억제 활성이 측정되지 않았다는 점이다."
    payload["summary"] = twice
    payload["sections"][0]["paragraphs"].append(twice)
    fails_with(payload, "same sentence appears twice")


def test_the_wrong_count_past_both_expansion_conditions_is_caught():
    """A run wrote 81 where summary.json records 84. Naming 84 as a required
    string was no use: the report says 84 elsewhere, of a solubility line."""
    payload = good_report()
    expansion = next(s for s in payload["sections"] if "확장" in s["heading"])
    expansion["paragraphs"][0] = (
        "유사도 0.30 이상은 296개, 성질까지 통과한 것은 81개다. "
        "sha256 순서로 513위부터 4096위까지 받았다. "
        "표본 3,576개에서 Ro5 통과 3,097개, 용해도까지 925개가 남았다. "
        "기본 498개 골격에 신규 3,260개가 더해졌다.")
    fails_with(payload, "similarity_at_least_0_30_and_property_pass is 84")


def test_a_tool_credited_to_a_person_is_caught():
    """A report wrote that a named individual's Chemprop library was used.
    No evidence file records an author for any of the tools."""
    payload = good_report()
    payload["sections"][1]["paragraphs"].append(
        "이세훈의 Chemprop 라이브러리로 D-MPNN을 학습했다.")
    fails_with(payload, "credited to a person")


def test_the_compound_that_missed_the_pose_gate_cannot_be_called_a_pass():
    """Its affinity is positive; it is the one between the 11 that docked and
    the 10 the report counts as passing."""
    payload = good_report()
    payload["sections"][1]["paragraphs"].append(
        "CHEMBL5313816은 친화도가 양수지만 자세 기준을 통과한 사례다.")
    fails_with(payload, "did not clear the pose criteria")


def test_a_caption_claiming_measured_values_is_caught():
    """A run captioned a table of predicted pIC50, logS, hERG and docking
    scores as a comparison with experimental values. None were measured."""
    payload = good_report()
    payload["sections"][2]["tables"][0]["caption"] = "예측값과 실험값을 비교한다."
    fails_with(payload, "nothing was measured")


def test_a_rule_about_the_writing_is_caught_whatever_its_wording():
    """Every rule named in the skill came back reworded. The verb is one of
    writing and the tense is the present: that is a rule, not a finding."""
    payload = good_report()
    payload["sections"][0]["paragraphs"][0] += " 채택한 실행의 값으로 쓰지 않는다."
    fails_with(payload, "writing rule")


def test_a_finding_in_the_present_tense_is_left_alone():
    """The first form of that check took any verb, and caught a hERG flag that
    does not catch and a contact that is not seen. Both are findings."""
    payload = good_report()
    payload["sections"][0]["paragraphs"][0] += (
        " CHEMBL1326069는 hERG 위험 표시에 걸리지 않는다."
        " THR124 쪽 접촉은 보이지 않는다.")
    _, problems = run(payload)
    check(not any("writing rule" in problem for problem in problems),
          f"these describe the compounds, not the writing: {problems}")


def test_an_identifier_no_evidence_file_holds_is_caught():
    """A run listed the expansion arm as CHEMBL5027135 and CHEMBL92978, where
    the evidence holds CHEMBL5027355 and CHEMBL9298. A grader can look one up."""
    payload = good_report()
    payload["sections"][0]["paragraphs"][0] += " 통과 ID는 CHEMBL5027135였다."
    fails_with(payload, "no evidence file holds")


def test_the_two_generation_subtractions_folded_into_one_are_caught():
    """A run wrote "유효 763개 중 무효 437개를 걸러 760개가 되었다", which takes
    437 away from 763 and still lands on 760. The two subtractions are
    separate: 1,200 − 437 = 763, then 763 − 3 = 760."""
    payload = good_report()
    generative = next(s for s in payload["sections"] if "생성" in s["heading"])
    generative["paragraphs"][0] = (
        "REINVENT4의 Mol2Mol 생성 모델을 썼다. "
        "유효 763개 중 무효 437개를 걸러 760개가 되었다. "
        "신규 골격은 375개이고 물성까지 통과한 것은 281개다.")
    fails_with(payload, "437 and 760 are put in one sentence")


def test_the_kept_count_called_the_count_before_is_caught():
    """The same run's table said 760 was the count before the seed repeats
    came out. 760 is what is left after they do."""
    payload = good_report()
    generative = next(s for s in payload["sections"] if "생성" in s["heading"])
    generative["paragraphs"][0] += " 포함 생성물 760개는 씨앗과 같은 3개 제외 전이다."
    fails_with(payload, "760 is called the count before")


def test_gnina_credited_with_making_structures_is_caught():
    """num_modes 5 is five poses of one ligand. A run wrote that GNINA
    generated five structures, which is REINVENT's job, not GNINA's."""
    payload = good_report()
    payload["sections"][1]["paragraphs"][0] += " GNINA는 4코어로 5개 구조를 생성했다."
    fails_with(payload, "GNINA is said to have generated structures")


def test_the_generation_table_without_the_kept_count_is_caught():
    """A run's generation table went from 763 straight to the scaffold counts,
    leaving out the 760 its prose and figure caption both rest on."""
    payload = good_report()
    generative = next(s for s in payload["sections"] if "생성" in s["heading"])
    generative["tables"][0]["rows"] = [["출력", "763"]]
    fails_with(payload, "no row for the 760 structures")


def test_the_old_no_docking_limitation_left_in_is_caught():
    """Before the three were docked, the skill told the report to call that a
    limitation. The sentence is exactly what a later run copies forward."""
    payload = good_report()
    payload["sections"][-1]["paragraphs"][0] += " 생성 분자는 도킹하지 않았다."
    fails_with(payload, "says the generated structures were not docked")


def test_a_number_spelled_out_in_words_is_caught():
    """A run wrote 3,584 as 삼천오백팔십사, in a table cell as well as the
    prose, where every other number in the report is in digits."""
    payload = good_report()
    payload["sections"][0]["paragraphs"][0] += " 표본은 삼천오백팔십사 개였다."
    fails_with(payload, "spelled out in words")


def test_an_english_word_nobody_listed_is_caught():
    """The check named the words already seen and so missed every word not yet
    seen. A report carried extrapol, translate, Operational and IDs."""
    payload = good_report()
    payload["sections"][0]["paragraphs"][0] += " 예측이 외삽 영역으로 extrapol 하고 있다."
    fails_with(payload, "English left")


def test_a_smiles_is_not_read_as_english():
    """A SMILES breaks into COc, Cc and ccc, which read as words. The first
    form of the check reported them and buried the real leftovers."""
    payload = good_report()
    payload["sections"][0]["paragraphs"][0] += (
        " 골격 SMILES는 COc1cccc(Oc2ccc3nnc(C(F)(F)F)n3n2)c1이고"
        " 다른 하나는 O=C(Cc1ccc2cccnc2c1)N1CCC2(CCC2)C1이다.")
    _, problems = run(payload)
    check(not any("English left" in problem for problem in problems),
          f"a SMILES is chemistry, not English: {problems}")


def test_a_total_that_matches_no_log_is_caught():
    """A run gave Vina's twelve records a total of 95.262 seconds. The twelve
    rows come to 89.743 and the earlier attempt to 140.010."""
    payload = good_report()
    payload["sections"][1]["paragraphs"][0] += " Vina 12건 합계 95.262초였다."
    fails_with(payload, "matches no log")


def test_a_word_that_begins_with_the_unit_does_not_crash():
    """초기 ends with the character used for seconds, and the comma before it
    was being read as the number. The checker died on a real report."""
    payload = good_report()
    model_table(payload)["rows"][0][-1] = "Vina 초기 시도, 초기 자세 비교"
    _, problems = run(payload)
    check(not any("초:" in problem for problem in problems),
          f"초기 is not a measurement in seconds: {problems}")


def test_an_empty_resource_cell_is_caught():
    """Two of seven model rows left a dash in the column being marked."""
    payload = good_report()
    model_table(payload)["rows"][0][-1] = "—"
    fails_with(payload, "say what it cost to run")


def test_dropping_tables_to_save_room_is_caught():
    """A run reached its budget by keeping only the model table."""
    payload = good_report()
    for section in payload["sections"][2:]:
        section.pop("tables", None)
    fails_with(payload, "it needs at least")


def test_a_total_credited_to_the_wrong_count_is_caught():
    """scores.csv holds twelve records; a run called their total eleven."""
    payload = good_report()
    model_table(payload)["rows"][1][-1] = "11건 3,599.4초"
    fails_with(payload, "wrong number of records")


def test_the_right_count_for_a_total_passes():
    payload = good_report()
    model_table(payload)["rows"][1][-1] = "12건 합계 3,599.4초"
    _, problems = run(payload)
    check(not any("number of records" in problem for problem in problems),
          f"the true count must pass: {problems}")


def test_a_library_on_the_wrong_model_is_caught():
    """The solubility network is a scikit-learn MLP, not chemprop."""
    payload = good_report()
    table = model_table(payload)
    table["rows"].append(["ESOL MLP", "logS 예측", "Chemprop, CPU"])
    fails_with(payload, "credited to a model that does not use it")


def test_a_comparison_row_naming_the_other_engine_passes():
    payload = good_report()
    table = model_table(payload)
    table["rows"].append(["Vina", "도킹 비교", "GNINA와 동일 12리간드"])
    _, problems = run(payload)
    check(not any("does not use it" in problem for problem in problems),
          f"a comparison row may name the engine it is compared with: {problems}")


def test_a_rule_moved_into_the_past_tense_is_still_caught():
    payload = good_report()
    model_table(payload)["caption"] = "사용한 모델. 소요시간은 기록된 값만 적었다."
    fails_with(payload, "repeats a writing rule")


def test_a_word_standing_in_for_another_is_caught():
    """A summary opened with 경전 where Lipinski 규칙 was meant."""
    payload = good_report()
    payload["summary"] = "ChEMBL 표본에서 경전과 용해도 필터로 126개를 추렸다."
    fails_with(payload, "a word landed where another was meant")


def test_a_plain_caption_is_left_alone():
    payload = good_report()
    payload["sections"][2]["figures"][0]["caption"] = (
        "단계별 후보 수를 나타낸다. 판정은 3차원 중원자 RMSD를 사용했다.")
    _, problems = run(payload)
    check(not any("writing rule" in problem for problem in problems),
          f"a descriptive caption must pass: {problems}")


def test_one_model_wearing_another_model_s_elapsed_time_is_caught():
    """A run put the docking total on the property predictor, which has none."""
    payload = good_report()
    table = model_table(payload)
    table["rows"][0][-1] = "12건 89.7초"
    table["rows"][1][-1] = "12건 89.7초"
    fails_with(payload, "same elapsed time")


def test_distinct_elapsed_times_are_left_alone():
    payload = good_report()
    table = model_table(payload)
    table["rows"][0][-1] = "12건 3,599.4초"
    table["rows"][1][-1] = "12건 89.7초"
    _, problems = run(payload)
    check(not any("elapsed" in problem for problem in problems),
          f"different timings must not be flagged: {problems}")


def test_a_section_restating_the_summary_is_caught():
    """One run opened by repeating its own summary almost word for word."""
    payload = good_report()
    payload["summary"] = ("ChEMBL 37 고정 표본 512개에서 Ro5를 통과한 454개를 추리고, "
                          "예측 용해도 기준으로 126개를 남긴 뒤 12개를 도킹했다. "
                          "자세 기준을 통과한 10개에서 서로 다른 골격 3개를 골랐다.")
    payload["sections"][0]["paragraphs"] = [payload["summary"]]
    fails_with(payload, "repeat each other")


def test_distinct_sections_are_not_called_repeats():
    payload = good_report()
    payload["summary"] = ("ChEMBL 37 표본에서 후보를 추려 최종 세 골격을 제안한다. "
                          "가장 큰 불확실성은 훈련 자료와의 낮은 유사도다.")
    payload["sections"][0]["paragraphs"] = [
        "특발두개내압상승은 코르티솔 재활성화 효소를 표적으로 삼을 수 있다는 가설에서 출발한다. "
        "비교 대상으로 PDE5A를 검토했고 임상 근거가 분명한 사례로 두었다."]
    _, problems = run(payload)
    check(not any("repeat" in problem for problem in problems),
          f"different passages must not be called repeats: {problems}")


def test_english_left_in_the_report_is_caught():
    payload = good_report()
    payload["sections"][0]["paragraphs"].append("이 분석의 Results는 아래와 같다.")
    fails_with(payload, "English")


def test_citation_paths_are_not_read_as_english():
    """A cited file called summary.json is not English left in the prose."""
    payload = good_report()
    payload["sections"][0]["sources"] = ["experiment/expansion/summary.json"]
    _, problems = run(payload)
    check(not any("English" in problem for problem in problems),
          f"citation paths must not trip the English check: {problems}")


def test_a_missing_report_is_reported():
    with tempfile.TemporaryDirectory() as tmp:
        _, problems = checker.verify(Path(tmp), ROOT)
    check(any("solar_report.json" in problem for problem in problems),
          "a missing report should be reported as such")


def main():
    tests = [value for name, value in sorted(globals().items()) if name.startswith("test_")]
    for test in tests:
        test()
        print(f"PASS {test.__name__}")
    print(f"{len(tests)} passed")


if __name__ == "__main__":
    main()
