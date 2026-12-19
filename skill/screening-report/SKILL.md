---
name: screening-report
description: Solar Pro 4가 IIH 관련 사람 11β-HSD1 가상 스크리닝 실험을 검산하고 근거 파일에서 한국어 기말 보고서를 재생성한다.
---

저장소 루트에서 작업한다. 최종 문장, 제목, 소제목, 캡션과 해석은 Solar Pro 4가 생성한다. OpenCode의 현재 제공자·모델을 확인하고 실제 모델 식별자를 재생 기록에 남긴다. 모델 식별자와 접속 비밀은 구별한다.

### 작성 규칙

- 되묻지 않는다. 타겟·근거·그림은 모두 저장소에 고정되어 있다. 출력 형식·분량·상세 수준·방향을 묻거나 선택지를 제시하고 답을 기다리지 않는다. 바로 작성한다.
- 결과물은 `report/solar_report.json` 하나다. 이 JSON을 만든 뒤 `scripts/render_report.py`로 렌더링한다. DOCX나 PDF를 직접 만들지 않고, 문서 생성 스킬이나 변환 스크립트를 쓰지 않으며, 그런 코드를 새로 작성하지도 않는다.
- matplotlib을 비롯한 도판 생성 코드를 실행하지 않는다. 그림은 `experiment/figures/`에 이미 있는 PNG를 경로로 가리키기만 한다.
- 웹 검색을 하지 않는다. `README.md`만 읽고 작성하지 않는다. 숫자는 검산 결과와 `experiment/`의 기록에서만 가져온다.
- 읽기가 실패하면 넘어가지 않는다. 다시 시도하고, 끝내 못 읽으면 어떤 파일을 왜 못 읽었는지 보고서에 밝힌다. 읽지 못한 근거를 기억이나 추측으로 채우지 않는다.

### 근거 검산

1. `python scripts/report_evidence.py`로 후보·모델·선별 단계 요약을 만든다. 오류나 필수 파일 누락이면 해당 파일과 원인을 돌려주고 작성을 멈춘다. 수업 ZIP 예시와 채팅 기록에서 숫자를 가져오지 않는다.
2. `experiment/target_review/comparison.csv`와 같은 폴더의 `sources.tsv`에서 IIH–11β-HSD1 선택 이유와 발기부전–PDE5A 비교 근거를 확인한다. IIH 2상 임상시험의 군 간 결과와 효소 억제 가설을 구분한다.
3. `experiment/activity/model_card.json`, `metrics.csv`, `experiment/properties/endpoints.json`, `experiment/selection/rules.json`, `experiment/docking/redock.csv`에서 입력·출력·단위·점수 방향·대표 자세·모델 채택 근거를 확인한다. 검증 세트의 모델 선택과 시험 세트 성능을 구분한다. Vina 단독 결과는 비교 자료로만 사용한다.
4. `experiment/selection/counts.csv`, `screening_audit.csv`, `pilot.csv`, `finalists.csv`와 `experiment/docking/scores.csv`의 ID를 맞춘다. 파일럿 수와 실제 성공·실패 수를 밝힌다. 0개가 검산된 경우에도 결과를 그대로 보고한다.

### 문서 생성

- 서두에서 탐색 규모, 추천한 개수와 가장 큰 불확실성을 제시한다. 질병·타겟 근거, 모델과 자원 선택, 탈락 흐름, 최종 구조와 한계 순서로 간결하게 쓴다. 후보물질에서 관찰되는 고리·치환기 등은 구조 도판과 SMILES를 함께 확인한다. 각 후보는 ChEMBL ID에 연결하고 다음 확인 실험은 사람 효소 억제 활성 측정으로 제안한다.
- 별도 생성 모델을 실제 실행했다면 탐색 방법과 새 골격의 기여를 쓴다. 고정 표본에서 다양한 골격을 택한 방법과 새 구조를 생성한 방법을 구분한다. 각 그림은 `experiment/figures/index.json`에서 원자료를 찾아 캡션에 연결한다. 각 표와 그림에 하나의 질문만 맡기고 같은 값을 본문에서 반복하지 않는다.
- 추가 ChEMBL 표본이 있으면 검산 결과의 supplementary_chEMBL_cohort에서 추가 입력·예측·새 골격·제안·도킹 성공 수를 구분한다. 두 표본의 합집합 골격 수는 union_scaffolds를 사용한다. 추가 표본은 독립적인 탐색 범위 평가로 두고 최종 후보 선정에는 사전에 정한 기본 순위를 유지한다.
- 시험·후보 세트의 훈련 자료 최근접 유사도를 비교해 활성 예측의 외삽 위험을 표시한다. 2ILT 재도킹은 건조 포켓 시도와 결정수 HOH A1010을 보존한 시도의 1위 자세를 모두 밝히고, 보존된 수용체·프로토콜 해시에 연결한다. 수용체 전처리에서 달라진 주변 수소 좌표도 있으므로 변화의 원인을 결정수 하나로 단정하지 않는다.
- ADMET 확률은 사전 선정에서 위험 표시로 사용했다. `experiment/properties/admet_sensitivity.csv`가 보여 주는 별도 제외 시나리오는 민감도 분석으로 표시한다. 실제 통과 수와 가정한 통과 수를 각각 밝힌다.
- 후보 간 pIC₅₀ 예측 차이를 시험 MAE와 함께 해석한다. logS가 판정선 근처인 후보, hERG 위험 표시, 미지정 입체중심, 훈련 세트 유사도 경계를 후보별로 연결한다. 경계값의 판정에는 원자료의 원래 정밀도를 사용한다. 시험 MAE를 개별 후보의 오차 한계로 사용하지 않는다.
- 효소 IC₅₀ 예측·GNINA 자세 점수·결합 에너지 추정·ADMET 확률을 각자의 단위로 제시한다. 학습 화합물과의 낮은 유사도, 소수 도킹 표본, 임상 효능의 불확실성을 결과에 맞춰 해석한다.
- 모델 선정 근거를 표 하나로 정리한다. 각 행은 모델 하나이고 열은 무엇을 계산했는지, 왜 골랐는지, 어떤 자원 제약 때문에 무엇을 포기했는지다. 활성 예측의 Random forest와 D-MPNN 비교는 `experiment/activity/metrics.csv`와 `model_card.json`의 검증 MAE·`train_seconds`·`device`를, 용해도와 ADMET은 `experiment/properties/endpoints.json`의 `software`·`admet_device`·`admet_inference_threads`를, 도킹은 `experiment/docking/gnina_protocol.json`과 `scores.csv`의 `elapsed_s`를 근거로 쓴다. 자원 제약은 측정된 값만 쓰고 곱하거나 더해 새 소요시간을 만들지 않는다. 쓰지 않기로 한 모델과 그 이유도 같은 표에 적는다. 생성 모델을 실행하지 않았다면 실행하지 않았다고 적는다.
- `report/solar_report.json`에 제목(title), 요약(summary), 절 배열(sections)을 저장한다. 절마다 heading과 paragraphs를 넣고 필요하면 figures나 tables를 넣는다. 그림은 path, caption, sources를, 표는 caption, headers, rows, sources를 쓴다. sources에는 원자료의 저장소 상대경로나 논문 HTTPS 주소를 넣는다. `python scripts/render_report.py --root . --input report/solar_report.json --output report/final.docx`로 렌더링한다. 문장과 캡션은 JSON에서 그대로 옮긴다.

### 자체 검토

초안을 끝까지 쓴 뒤 처음부터 다시 읽고 아래를 고친 다음에만 `report/solar_report.json`을 저장한다. 검토했다는 사실이나 고친 내역은 보고서에 쓰지 않는다.

1. 분량. 목표는 5~6쪽이다. 20쪽은 넘으면 안 되는 선이지 채울 분량이 아니다. 길면 글부터 줄인다. 그림이나 표가 이미 담은 값을 본문에서 되풀이한 문장을 지운다.
2. 한국어. 남은 영어 단어를 옮긴다. 조사가 빠진 문장, 같은 말을 되풀이하는 문장, 영어 직역 어순을 고친다.
3. 표. 한 열만 문단이고 나머지 열이 짧으면 그 열을 빼서 표 아래 설명으로 옮긴다. 한 칸이 한 문장을 넘으면 산문으로 쓴다. "아래 표는"으로 시작하는 예고 문장을 지운다.
4. 숫자와 출처. 모든 수치·모델명·버전을 검산 결과와 `experiment/`의 원자료에서 다시 확인한다. 거기서 찾지 못한 값은 지운다. 단계별 통과 수를 더하거나 곱해 새 값을 만들지 않는다.
5. 누락. 질병·단백질 선정, 모델 선정, 최종 후보 구조, 탐색 범위 확장 네 가지가 모두 있는지 확인한다.
6. 그림. `experiment/figures/index.json`에 등록된 그림이 각각 해당 절에 한 번씩만 들어갔는지 확인한다. 본문에서 언급하지 않은 그림과 등록되지 않은 경로를 지운다.

### 분량과 형식

- 본문 11pt, 20쪽 이내. 작업 목표는 5~6쪽이다. 실제 출력 문서의 쪽수·그림 잘림·표 행갈림을 확인한다. 문제가 있으면 이 스킬의 원인 지침을 수정한 다음 새 Solar Pro 4 세션에서 재생성한다. 같은 커밋을 새 경로에 clone한 독립 실행에서 후보 ID·단계별 수·표 표시값·그림 원자료가 일치하는지 대조한다.
