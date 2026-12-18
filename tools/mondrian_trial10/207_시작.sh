#!/usr/bin/env bash
set -euo pipefail
[[ $(hostname -s) == instance-207 ]] || { echo '207번에서 실행하세요.' >&2; exit 1; }
cd /data/mfm/control/trial10_261218/prefetch10/tools
sha256sum -c SHA256SUMS
export PYTHONDONTWRITEBYTECODE=1
export PATH=/data/mfm/software/miniforge3/envs/jj_mfm/bin:/usr/bin:/bin
/data/mfm/software/miniforge3/envs/jj_mfm/bin/python prefetch10.py prepare
condor_q -nobatch -af ClusterId ProcId MFMPrefetchSample DAGNodeName JobStatus RemoteHost
