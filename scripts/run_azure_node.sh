#!/usr/bin/env bash
# 기존 환경 설치와 공식 내장 큐로 VM별 우선 3명만 실행함.
set -euo pipefail
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-1}
export OPENBLAS_NUM_THREADS=${OPENBLAS_NUM_THREADS:-1}
export MKL_NUM_THREADS=${MKL_NUM_THREADS:-1}
export NUMEXPR_NUM_THREADS=${NUMEXPR_NUM_THREADS:-1}
if [[ $# -lt 2 || $# -gt 3 || ( $# -eq 3 && $3 != --plan ) ]]; then
  echo '사용법: bash scripts/run_azure_node.sh node_01|node_02|node_03|node_04 /마운트된/작업루트 [--plan]' >&2
  exit 2
fi
NODE=$1
WORK_ROOT=$2
CODE_ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
cd "$CODE_ROOT"
if [[ ${3:-} == --plan ]]; then
  exec python3 tools/azure_three_nodes.py "$NODE" "$WORK_ROOT" --plan
fi
# 설치 전에 실제 CPU/cgroup·RAM·디스크와 기존 설정을 점검함.
PLAN=$(python3 tools/azure_three_nodes.py "$NODE" "$WORK_ROOT")
WORK_ROOT=$(python3 -c 'import json,sys; print(json.load(sys.stdin)["work_root"])' <<< "$PLAN")
exec 9>"$WORK_ROOT/azure_node.lock"
flock -n 9 || { echo '[오류] 같은 작업 루트에서 이미 실행 중입니다.' >&2; exit 1; }
exec > >(tee -a "$WORK_ROOT/run.log") 2>&1
printf '[%s] %s 환경 설치·다운로드·전처리 시작\n' "$(date -Is)" "$NODE"
printf '%s\n' "$PLAN"
export MFM_CONDA_ROOT="$WORK_ROOT/conda"
export PYTHONPATH="$CODE_ROOT:$CODE_ROOT/src:$CODE_ROOT/vendor/MFM-DNARNAFM:${PYTHONPATH:-}"
source handoff/environment.sh
handoff_environment
"$PYTHON_BIN" -m pip install --no-deps -r requirements.txt
bash 00_environment.sh verify-core
export TMPDIR="$WORK_ROOT/tmp"
ARGS=(--target azure_main --config "$WORK_ROOT/job.json" --executor local)
while IFS= read -r sample; do ARGS+=(--sample "$sample"); done < <(
  "$PYTHON_BIN" -c 'import json,sys; print("\n".join(json.load(sys.stdin)["samples"]))' <<< "$PLAN"
)
"$PYTHON_BIN" - <<'PY'
import hashlib, importlib.metadata, json, os, platform
from pathlib import Path
root = Path(os.environ['TMPDIR']).parent
report = {'python': platform.python_version(), 'requirements_sha256':
          hashlib.sha256(Path('requirements.txt').read_bytes()).hexdigest(),
          'packages': {name: importlib.metadata.version(name) for name in
                       ('numpy', 'pandas', 'pysam', 'zarr', 'numcodecs', 'biopython', 'pyBigWig')}}
(root / 'environment.json').write_text(json.dumps(report, indent=2) + '\n')
PY
bash run_pipeline.sh doctor --config "$WORK_ROOT/job.json"
bash run_pipeline.sh dry-run "${ARGS[@]}" > "$WORK_ROOT/processing_plan.json"
bash run_pipeline.sh prepare "${ARGS[@]}"
bash run_pipeline.sh run "${ARGS[@]}"
printf '[%s] %s 공식 큐 종료. data/state의 batch_summary.json에서 샘플별 결과를 확인하세요.\n' "$(date -Is)" "$NODE"
