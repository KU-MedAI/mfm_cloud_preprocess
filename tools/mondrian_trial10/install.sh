#!/usr/bin/env bash
# 207에서 GitHub export의 검증 도구를 설치하고 기존 trial10 선행수신을 시작한다.
set -euo pipefail
[[ $(hostname -s) == instance-207 ]] || { echo '207번에서 실행하세요.' >&2; exit 1; }
MFM_SRC=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
MFM_OPS=/data/mfm/control/trial10_261218/prefetch10
MFM_DST="$MFM_OPS/tools"
cd "$MFM_SRC"
sha256sum -c SHA256SUMS
[[ ! -L "$MFM_OPS" && ! -L "$MFM_DST" ]] || { echo '운영 경로가 링크입니다.' >&2; exit 1; }
mkdir -p "$MFM_OPS"
exec 9>"$MFM_OPS/deploy.lock"
flock -n 9 || { echo '기존 설치/제출 작업이 실행 중입니다.' >&2; exit 1; }
if [[ -e "$MFM_OPS/submission.json" ]]; then
    echo "기존 제출 기록이 있습니다. 재설치/재제출하지 않습니다: $MFM_OPS/submission.json"
    condor_q -nobatch -af ClusterId ProcId MFMPrefetchSample DAGNodeName JobStatus RemoteHost
    exit 0
fi
mkdir -p "$MFM_DST"
MFM_FILES=(prefetch10.py worker.sh 207_시작.sh install.sh README.md SHA256SUMS)
for MFM_FILE in "${MFM_FILES[@]}"; do
    if [[ -L "$MFM_DST/$MFM_FILE" ]]; then
        echo "기존 파일이 링크입니다: $MFM_DST/$MFM_FILE" >&2
        exit 1
    fi
    if [[ -e "$MFM_DST/$MFM_FILE" ]] && ! cmp -s "$MFM_SRC/$MFM_FILE" "$MFM_DST/$MFM_FILE"; then
        echo "기존 파일과 달라 덮어쓰지 않습니다: $MFM_DST/$MFM_FILE" >&2
        exit 1
    fi
done
for MFM_FILE in "${MFM_FILES[@]}"; do
    cp -n -- "$MFM_SRC/$MFM_FILE" "$MFM_DST/$MFM_FILE"
done
(cd "$MFM_DST"; sha256sum -c SHA256SUMS)
flock -u 9
exec 9>&-
exec bash "$MFM_DST/207_시작.sh"
