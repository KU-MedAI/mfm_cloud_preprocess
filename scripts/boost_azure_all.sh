#!/usr/bin/env bash
# NAS에 등록된8대만 접속하며 인증/실행 실패는 보류하고 다음 VM을 계속 처리함.
set -euo pipefail
CODE_ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
cd "$CODE_ROOT"
SOURCES=${1:-/NFS_DATA3/mfm_data/_transfer_lists/261207_azure/sources.tsv}
IDENTITY=${2:-$HOME/.ssh/mfm_azure_nas}
MFM_ROWS=$(/usr/bin/python3 - "$SOURCES" "$IDENTITY" <<'PY'
from contextlib import redirect_stdout
from pathlib import Path
import sys
sys.path.insert(0,'tools')
from pull_azure_completed import load_sources
key=Path(sys.argv[2]).expanduser()
if not key.is_file() or key.stat().st_mode & 0o077:
    raise SystemExit('NAS SSH 개인키 경로/권한 확인 필요. 기존 등록키600권한을 사용하세요.')
with redirect_stdout(sys.stderr):rows=load_sources(sys.argv[1])
for row in rows:print('\t'.join(row[k] for k in ('node','host','user','port')))
PY
)
success=0
while IFS=$'\t' read -r node host user port; do
  printf '\n[%s] %s %s 원본16범위 적용\n' "$(date -Is)" "$node" "$host"
  if ssh -n -p "$port" -i "$IDENTITY" \
      -o IdentitiesOnly=yes -o BatchMode=yes -o ConnectTimeout=10 \
      -o ConnectionAttempts=1 -o ServerAliveInterval=15 -o ServerAliveCountMax=2 \
      "$user@$host" \
      'set -e; cd "$HOME/mfm_azure"; GIT_TERMINAL_PROMPT=0 git pull --ff-only origin jungjin/azure-three-nodes-261207; bash scripts/boost_azure_downloads.sh'; then
    printf '[설정·재개 요청 성공] %s\n' "$node"
    success=$((success+1))
  else
    printf '[보류] %s: SSH 인증/접속 또는 원격 실행 로그 확인 필요. 다음 VM을 진행합니다.\n' "$node" >&2
  fi
done <<< "$MFM_ROWS"
printf '\n[집계] 설정·재개 요청 성공 %s/8대. 실제16범위 수신은 각VM 로그로 확인하세요. 보류/미등록은 위 안내를 확인하세요.\n' "$success"
[[ $success -eq 8 ]]
