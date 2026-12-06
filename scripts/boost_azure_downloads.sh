#!/usr/bin/env bash
# 기존 큐/샘플/부분파일을 보존하며 해당 VM의 개인 수신만16범위로 전환함.
set -euo pipefail
CODE_ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
cd "$CODE_ROOT"
/usr/bin/python3 tools/azure_download_tune.py --config /mnt/mfm/job.json --apply
MFM_NODE=$(/usr/bin/python3 -c 'import json; print(json.load(open("/mnt/mfm/job.json"))["run_id"].removeprefix("azure_short_").removesuffix("_261207"))')
if flock -n /mnt/mfm/azure_node.lock true; then
  nohup setsid bash scripts/run_azure_node.sh "$MFM_NODE" /mnt/mfm \
    >> /mnt/mfm/node_resume.log 2>&1 < /dev/null &
  printf '[%s] %s 종료된 공식 큐 재개 요청 PID=%s\n' "$(date -Is)" "$MFM_NODE" "$!"
else
  printf '[%s] %s 기존 큐 유지. 재개 대상 수신은 약30초의 재시도 대기 후 이어집니다.\n' "$(date -Is)" "$MFM_NODE"
fi
