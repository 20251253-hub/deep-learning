"""Generate the report with Upstage Solar Pro 4 after offline evidence preflight."""
import argparse
import hashlib
import json
import os
import sys
from datetime import datetime, timezone
from pathlib import Path
from urllib.request import Request, urlopen

from report_evidence import verify


MODEL = "solar-pro-4-260806"
API = "https://api.upstage.ai/v1/chat/completions"


def encode(obj):
    return json.dumps(obj, ensure_ascii=False, indent=2).encode("utf-8")


def inputs():
    facts = verify()
    skill = Path("skill/screening-report/SKILL.md").read_text(encoding="utf-8")
    sources = Path("experiment/target_review/sources.tsv").read_text(encoding="utf-8-sig")
    protocol = Path("experiment/docking/gnina_protocol.json").read_text(encoding="utf-8")
    rules = Path("experiment/selection/rules.json").read_text(encoding="utf-8")
    return [
        {"role":"system","content":skill},
        {"role":"user","content":
         "검산을 마친 실제 저장소 자료를 아래에 제공한다. 한국어 보고서 JSON 객체만 반환하라. "
         "sections에는 heading, paragraphs, 그리고 필요한 figures 또는 tables를 쓴다. "
         "표 셀은 짧은 단일 값으로 유지하고 모든 수치의 출처와 단위를 명시한다. "
         "후보 ID는 각자 구조 특징·점수·한계와 연결한다. 그림은 등록된 file 값을 path로 쓴다. "
         "아래 상대경로는 코드에서 실행해 읽은 파일의 경로다.\n"
         + sources + "\nexperiment/docking/gnina_protocol.json\n" + protocol
         + "\nexperiment/selection/rules.json\n" + rules
         + "\n검산 결과\n" + encode(facts).decode("utf-8")}
    ]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--generate", action="store_true", help="Send one authenticated API request")
    parser.add_argument("--output-dir", type=Path, default=Path("report"),
                        help="Use a separate empty output directory for an independent replay")
    args = parser.parse_args()
    try:
        messages = inputs()
    except (OSError, ValueError, KeyError) as error:
        sys.exit(f"Report preflight: {error}")
    request_body = encode({"model":MODEL, "messages":messages, "temperature":0,
                           "reasoning_effort":"high", "max_tokens":32000,
                           "response_format":{"type":"json_object"}})
    in_hash = hashlib.sha256(request_body).hexdigest()
    if not args.generate:
        print(f"Offline preflight passed. Model {MODEL}. Prompt SHA256 {in_hash}.")
        return
    key = os.environ.get("UPSTAGE_API_KEY")
    if not key:
        sys.exit("UPSTAGE_API_KEY is not configured in this process.")
    out = args.output_dir
    if (out / "solar_report.json").exists():
        sys.exit("Solar output already exists here. Choose a separate --output-dir for this run.")
    req = Request(API, data=request_body, headers={"Authorization":"Bearer "+key,
                  "Content-Type":"application/json", "User-Agent":"W13-IIH-screening"})
    with urlopen(req, timeout=240) as response:
        result = json.load(response)
    # Preserve the raw response before validating. A rejected request costs an
    # account-wide rate-limit slot, so a failed check must not discard the reply.
    out.mkdir(parents=True, exist_ok=True)
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    (out / f"solar_raw_response_{stamp}.json").write_bytes(encode(result))
    actual = result.get("model","")
    if actual not in {MODEL,"solar-pro4-260806","solar-pro-4","solar-pro4"}:
        raise ValueError(f"Unexpected reported model {actual!r}")
    choice = result["choices"][0]
    if choice["finish_reason"] != "stop":
        raise ValueError(f"Incomplete response: {choice['finish_reason']}")
    content = choice["message"]["content"]
    doc = json.loads(content)
    if not (isinstance(doc.get("title"),str) and isinstance(doc.get("summary"),str) and doc.get("sections")):
        raise ValueError("Report does not have the renderer's required fields")
    output = out / "solar_report.json"
    with output.open("xb") as f:
        f.write(content.encode("utf-8"))
    receipt = {"provider":"Upstage","model_requested":MODEL,"model_returned":actual,
               "response_id":result["id"],"usage":result.get("usage"),"endpoint":API,
               "completed_utc":datetime.now(timezone.utc).isoformat(),"prompt_sha256":in_hash,
               "output_sha256":hashlib.sha256(output.read_bytes()).hexdigest()}
    (out / "solar_receipt.json").write_bytes(encode(receipt))
    print(f"Solar output saved to {output}")


if __name__ == "__main__":
    main()
