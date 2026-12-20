# IIH 관련 11β-HSD1 억제 후보 가상 스크리닝

사람 11β-HSD1 효소의 억제 활성, 용해도, ADMET, 결합 자세를 바탕으로 후속 실험 후보를 고르는 딥러닝 기말 프로젝트다. 질병 후보 비교 원자료는 `experiment/target_review/`, 파이썬 코드는 `scripts/`, 보고서 생성 지침은 `skill/screening-report/SKILL.md`에 있다.

## 보고서 재현

저장소 루트에서 Python으로 `python scripts/report_evidence.py`를 실행하면 저장된 계산 결과를 오프라인으로 검산한다. 출력의 후보 ID·단계별 수·모델 성능·그림 근거를 사용한다. 오류가 나면 표시된 원자료를 먼저 확인한다.

수업 환경의 OpenCode에서 Solar Pro 4를 선택하고, 새 세션에 “skill/screening-report/SKILL.md를 읽고 그 지침대로 보고서를 생성해 줘”라고 입력한다. 스킬은 `report/solar_report.json`을 쓰고 `scripts/render_report.py`로 `report/final.docx`를 렌더링하게 한다. 렌더러는 표준 라이브러리만으로 동작한다. `scripts/report_requirements.txt`의 Pillow는 선택 사항이며, 설치돼 있으면 그림이 정상적으로 디코딩되는지 추가로 확인한다. Windows에서 Word가 있으면 렌더링 명령에 `--verify-pages`를 붙여 실제 페이지 수를 검사할 수 있다. 다른 빈 폴더에 같은 제출 커밋을 clone하고 새 Solar 세션에서 반복한다.

보고서가 계약을 지켰는지는 `python scripts/verify_report_output.py --report-dir report --render`가 판정한다. `--render`는 JSON에서 DOCX를 먼저 만들고 그 결과를 검사하므로, 스킬의 고치고-다시보는 반복이 명령 하나로 끝난다. 실패한 회차의 로그를 보면 JSON을 고친 뒤 다시 렌더링하지 않고 멈춘 경우가 있어 두 단계를 합쳤다. 검사 항목은 세 갈래다. **빠진 것**으로 필수 네 항목, 실제로 사용한 모델, 등록된 그림 전부, 표 세 개의 하한을 본다. **분량과 형식**으로 본문 글자수, 표의 열·행·칸·캡션 한도, Word로 측정한 실제 쪽수, 되묻는 문장, 한국어에 남은 영어, 소수점 다섯 자리 이상으로 남은 원자료 값을 본다. **사실관계**로 소요시간이 다른 모델에서 옮겨 오지 않았는지, `N건 X초`의 건수가 그 합계를 담은 로그의 행 수와 맞는지, 라이브러리가 그것을 쓰는 모델 행에만 적혔는지, 요약과 절이 같은 문장을 되풀이하지 않는지, 캡션이 작성 규칙을 옮겨 적지 않았는지를 본다. 문제가 있으면 한 줄씩 출력한 뒤 0이 아닌 코드로 끝난다.

사실관계 검사는 근거 파일을 직접 읽어 대조한다. 예를 들어 `experiment/docking/scores.csv`의 행 수와 `elapsed_s` 합계를 함께 읽으므로, 합계 3599.4초를 `11건`(도킹 성공 수)으로 적으면 12행과 어긋나 걸린다. 다만 모든 수치의 출처를 자동으로 확인하지는 못한다. 근거 뭉치에 숫자 문자열이 22만 개여서 전면 대조는 오탐과 미탐을 함께 내므로 만들다 폐기했고, 스킬의 자체 검토가 이 부분을 사람 손으로 맡는다. 스킬은 생성 직후 이 명령을 직접 실행해 `PASS`가 나올 때까지 고치도록 되어 있다.

채점 명령의 성공률은 `experiment/repro/generation_runs.csv`에 회차별로 기록돼 있다. 스킬을 고정한 채 같은 명령을 반복 실행하고 각 결과를 판정기로 채점했으며, 배치가 바뀌는 지점마다 무엇을 고쳤는지 함께 적었다. 가장 크게 바뀐 것은 렌더링을 판정기 안으로 넣은 일이다. 그 전까지 실패한 회차의 로그는 JSON을 고친 뒤 다시 렌더링하지 않고 멈춘 자리에서 끝나 있었고, 고치고-실행하고-읽는 한 단계짜리 반복으로 바꾼 뒤 통과율과 소요시간이 함께 좋아졌다.

판정기를 통과한 보고서를 사람이 처음부터 끝까지 읽어 근거 파일과 맞춰 본 결과, 판정기가 아직 보지 못하는 종류의 틀린 문장이 매 회차 나왔다. 없는 사람 이름을 도구 앞에 붙이고, SMILES를 눈으로 읽어 스파이로 사이클로부탄을 사이클로헥산이라 부르고, 자세 기준을 통과한 화합물을 친화도가 양수여서 탈락했다고 쓰고, 어느 로그에도 없는 합계를 적고, 확장 제안의 화합물 ID를 `CHEMBL5027355` 대신 `CHEMBL5027135`로 적었다. 읽어서 찾은 것은 그때마다 판정기의 검사와 시험으로 옮겼으므로 같은 문장은 다음 회차에서 다시 나올 수 없다. 두 가지는 검사 설계 자체가 틀려 있었다. 영어 검사는 **금지 목록**이라 목록에 없는 낱말이 모두 지나갔고 — 한 회차가 `extrapol`, `translate`, `Operational`, `ranking`, `backfill`, `IDs`를 그대로 실어 날랐다 — 허용 목록으로 뒤집은 뒤에야 읽혔다. 초 단위 검사는 `초` 뒤에 한글이 오면 건너뛰도록 돼 있었는데, 한국어는 수치 뒤에 거의 항상 조사가 붙으므로(`89.743초는`, `3,599.4초로`) 사실상 아무 문장도 읽지 못하고 있었다. 지시문 누출도 낱말을 막을 때마다 표현을 바꿔 돌아왔고, 쓰기 동사의 현재형 부정(`쓰지 않는다`)을 시제로 거르고 나서야 잡혔다. 화합물 ID는 더 이상 목록으로 막지 않는다. `experiment/` 아래 모든 CSV·JSON에서 ID를 모아, 보고서에 있는데 근거에 없는 ID가 하나라도 있으면 실패한다.

지금 올라간 보고서는 열 번째 배치의 `final6`이다. 열두 쪽, 본문 8,017자, 그림 일곱 장, 표 여섯 개, 본문 11pt다. 확장 제안 열두 개의 화합물 ID를 `experiment/expansion/proposed_batch.csv`와 하나씩 맞췄고, 효소가 코르티손에서 코르티솔을 만드는 방향, 최종 후보 셋 중 저유사도 플래그가 둘에만 붙고 셋째는 정확히 0.300이라 붙지 않는다는 점, `CHEMBL5313816`이 도킹에는 성공하고 자세 기준에서만 떨어졌다는 점, 큐레이션이 6,441건에서 아홉 항목을 모두 뺀 뒤 841건이라는 점이 모두 근거와 맞는다. 지어낸 값은 없다. 이 회차는 바로 앞 회차 `final4`를 사람이 끝까지 읽어 사실을 확인한 뒤, 거기 남아 있던 표기 셋(`공결절`→`공결정`, `출력값는`→`출력값은`, `사전에등록`→`사전에 등록`)을 판정기에 넣고 다시 생성해 얻은 것이다. 바뀐 줄은 일곱 개였고 다른 문장은 한 글자도 달라지지 않았다. 보고서 본문을 손으로 고치지 않는다는 조건을 지킨 채 표기를 고치는 길이 이것이다.

새 clone에서 채점을 흉내 내 확인한 것: `experiment/`·`skill/`·`report/` 세 폴더가 있고, `report/final.docx`와 `report/solar_report.json`이 들어 있으며, `python scripts/report_evidence.py`가 0으로 끝나고, `index.json`에 등록된 그림 일곱 장이 모두 해석되며 보고서가 그 일곱 장을 모두 쓰고, `test_verify_report_output.py` 48개와 `test_render_report.py` 8개가 통과한다.

한 회차는 `redock_overlay.png`를 `experiment/figures/`에서 찾지 못하자 그 파일을 복사해 넣고 `index.json`을 복사본 경로로 고쳤다. 등록된 일곱 장 중 이 한 장만 `experiment/docking/`에 있기 때문이다. 그 상태에서 채점한 다음 두 회차는 빠뜨리지 않은 그림을 빠뜨린 것으로 기록됐고, 원인을 찾는 데 `git status`가 필요했다. 다른 회차는 1,011초를 쓰면서 검사를 한 번만 돌리고, 그 시간에 이 README의 제목에 "테스트"를 붙였다. 로그에 `README.md의 짧은 부분을 편집해봅니다`라고 남아 있다. 그 회차가 내놓은 보고서는 본문 524자에 표가 없었다. 지금은 판정기가 `report/` 밖의 추적 파일이 커밋과 달라지면 그 자리에서 실패로 처리한다. 저장소의 나머지는 보고서를 쓰기 위한 입력이지 보고서가 바꿀 대상이 아니다.

두 검사 도구에도 시험이 붙어 있다. `python scripts/test_render_report.py`는 렌더러의 고정 요구사항(본문 11pt, 내용에 비례한 표 열 너비, Pillow 없는 환경에서의 동일한 출력)을, `python scripts/test_verify_report_output.py`는 판정기가 각 위반을 실제로 잡는지와, 정상인 보고서를 잘못 잡지 않는지를 함께 확인한다. 경계가 되는 쌍을 둔 까닭은 처음 만든 검사들이 지나치게 넓었기 때문이다. 캡션 검사는 "제외된 구조는 골격 수에 넣지 않았다"를, 라이브러리 검사는 비교 표의 "GNINA와 동일 12리간드"를 잘못 잡았다. 둘 다 참인 설명이어서 범위를 좁혔고, 그 자리를 시험으로 고정했다. 판정기가 생성 중단 시점을 정하므로 이 시험이 함께 통과해야 한다.

Upstage API를 사용하는 환경에서는 `python scripts/solar_report.py`가 전송 없이 입력을 점검한다. 인증·과금이 준비된 경우 `--generate`로 스킬과 검산 결과를 Solar Pro 4에 한 번 보내 원문 JSON과 모델 응답 영수증을 얻는다. 이후 `python scripts/render_report.py --root . --input report/solar_report.json --output report/final.docx --verify-pages`로 Word 문서를 만든다.

제출 문서가 이미 들어 있는 새 clone에서는 `python scripts/solar_report.py --generate --output-dir .work/solar-replay`로 독립 응답을 저장하고, 렌더러의 입력·출력 경로도 해당 폴더로 지정한다. 계산 근거만 먼저 시험할 때는 `python scripts/replay_check.py`가 오프라인으로 새 clone 비교와 필수 파일 누락 검사를 수행한다.

## 계산 재현

계산은 저장소 루트에서 수행한다. 활성 학습 환경과 ADMET 환경의 의존성은 각각 `scripts/activity_requirements.txt`, `scripts/properties_requirements.txt`에 고정했다. Python 3.11 가상환경을 분리해 사용한다. 아래 명령은 해당 환경의 Python을 가리킨다.

| 작업 | 명령 또는 근거 파일 |
|---|---|
| 측정값 정제, 골격 분할, 활성 모델 학습 | `python scripts/activity_data.py curate` → `python scripts/activity_model.py train` |
| 후보 표준화, 알려진 표적 화합물 제외 | `python scripts/library_prepare.py --known experiment/data/activity_known_structures.csv` |
| 후보 예측과 모델 검산 | `python scripts/activity_model.py predict` → `python scripts/activity_verify.py`. 용해도·ADMET은 `python scripts/properties_predict.py` |
| 도킹 목록 | `python scripts/selection.py pilot`. 선택 규칙은 `experiment/selection/rules.json`, 계산 환경과 포켓은 `experiment/docking/` |
| 구조 생성과 채점 | REINVENT4 환경에서 `python -m reinvent.Reinvent .work/reinvent-run/sampling.toml` → 라이브러리 환경에서 `python scripts/reinvent_screen.py` |
| 생성 구조 도킹 | `python scripts/reinvent_propose.py` → `python scripts/docking_gnina.py redock --retain-site-water --run-dir experiment/reinvent/docking` → 같은 명령의 `pilot --candidates experiment/reinvent/proposed_batch.csv` → `python scripts/docking_verify.py --run-dir experiment/reinvent/docking --candidates experiment/reinvent/proposed_batch.csv` → `python scripts/reinvent_dock_summary.py` |
| 최종 판정과 도판 | `python scripts/selection.py final` → `python scripts/properties_sensitivity.py` → `python scripts/figures.py` → `python scripts/report_evidence.py` |

훈련 원자료는 `experiment/data/activity_source/`에, 기준 구조와 리간드 출처는 `experiment/docking/inputs/`에 보존한다. W13 자료에서 추출한 ChEMBL 37 표본의 ID와 원본 SMILES, 표본 선택 규칙과 해시는 `experiment/data/library_sample.csv`, `experiment/data/library_source.json`에 있다. 공개 데이터 출처는 [ChEMBL 37](https://ftp.ebi.ac.uk/pub/databases/chembl/ChEMBLdb/releases/chembl_37/)과 [PDB 2ILT](https://www.rcsb.org/structure/2ILT)다.

## 두 표본의 차이

기본 표본은 고정 해시 순위 1~512번이다. 최종 후보는 이 표본에서 사전에 고른 12개의 GNINA 결과와 `experiment/selection/rules.json`으로 결정한다. 추가 표본은 같은 배포 파일의 513~4,096번이다. 추가 데이터의 계산 요약과 `proposed_batch.csv`는 도킹 전 상태를 보존한다. 후속 실제 계산은 `experiment/expansion/docking/scores.csv`에서 확인한다. 두 실험은 같은 포켓과 CNN을 사용하고 후보 명단과 결과 경로는 별도로 유지한다.

## 구조 생성

선별이 고른 최종 후보 3개를 씨앗으로 [REINVENT4](https://github.com/MolecularAI/REINVENT4) v4.9의 Mol2Mol 생성 모형에 넣어 씨앗당 400개를 다항 추출했다. 설정은 `.work/reinvent-run/sampling.toml`, 생성 결과와 단계별 수는 `experiment/reinvent/`에 있다. REINVENT4는 `torch==2.13`을 고정하고 선별 모델은 2.15를 쓰므로 생성만 별도 가상환경에서 수행했다. 생성 구조의 채점은 `scripts/reinvent_screen.py`가 하며, 앞에서 학습한 `experiment/activity/rf.joblib`과 `dmpnn.pt`를 해시로 확인한 뒤 **다시 학습하지 않고** 그대로 사용한다. 용해도와 ADMET도 선별에서 쓴 것과 같은 경로를 탄다. 사전 학습 모형(`mol2mol_similarity.prior`, 77.4 MB)은 용량 때문에 저장소에 포함하지 않았고, 해시는 `experiment/reinvent/rules.json`에 있다.

생성 분자를 전부 도킹하기에는 비용이 커서, 물성 조건을 통과하면서 신규 골격인 281개 중 예측 pIC₅₀ 상위 3개만 도킹했다(`scripts/reinvent_propose.py`, 동점은 ID 오름차순). **이 3개는 예측을 본 뒤에 고른 추림이지 사전에 떼어 둔 시험 세트가 아니다.** 도킹은 선별과 같은 수용체·같은 결정수 HOH A1010·같은 GNINA 설정으로 수행했고, `docking_gnina.py`가 이 배치의 설정이 검증된 주 설정과 다르면 실행을 거부한다. 이 배치에서 NN1을 다시 도킹한 대칭 보정 RMSD는 1.2489 Å으로 주 실행과 같았다. 3건 모두 도킹에 성공했고 3건 모두 자세 기준을 통과했다. 결과와 비교값은 `scripts/reinvent_dock_summary.py`가 `experiment/reinvent/docking_summary.json`에 정리한다. 최종 후보 3개는 바꾸지 않았다.

## 도킹 재검산과 재실행

예측값과 자세 파일은 저장소에 포함돼 있다. 저장된 분자 자세를 다시 읽고 RMSD·ID·입체화학을 검산하려면 `scripts/docking_requirements.txt` 환경에서 `python scripts/docking_verify.py`를 실행한다. 추가 표본에는 `--run-dir experiment/expansion/docking --candidates experiment/expansion/proposed_batch.csv`를 붙인다.

GNINA를 다시 실행할 때는 같은 버전의 실행 파일을 PATH에 두고 `python scripts/docking_gnina.py redock --binary gnina --retain-site-water`로 기준 리간드를 확인한다. 같은 인수로 `redock`을 `pilot`로 바꾸면 후보를 계산한다. 동일한 검증 이력이 있는 자세는 재사용한다. 도킹 버전·수용체 해시·실행 시간을 원자료와 대조한다. 건조 포켓과 결정수를 보존한 포켓의 검증 시도는 `experiment/docking/redock_attempts/`에 기록했다.
