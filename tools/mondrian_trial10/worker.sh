#!/usr/bin/env bash
set -euo pipefail
cd /data/mfm/code/mfm_cloud_preprocess
export PATH=/data/mfm/software/miniforge3/envs/jj_mfm/bin:/usr/bin:/bin
export PYTHONPATH=/data/mfm/code/mfm_cloud_preprocess:/data/mfm/code/mfm_cloud_preprocess/src:/data/mfm/code/mfm_cloud_preprocess/vendor/MFM-DNARNAFM
export PYTHONDONTWRITEBYTECODE=1
export MFM_CORE_ENV=/data/mfm/software/miniforge3/envs/jj_mfm
export MFM_RESOURCE_RESERVATIONS=0
exec /data/mfm/software/miniforge3/envs/jj_mfm/bin/python /data/mfm/control/trial10_261218/prefetch10/tools/prefetch10.py worker "$1"
