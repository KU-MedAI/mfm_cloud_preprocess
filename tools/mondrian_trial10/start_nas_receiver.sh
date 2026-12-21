#!/usr/bin/env bash
# korea-1의 NAS3에서 몬드리안 trial10 완료본 수신기를 한 번 기동한다.
set -euo pipefail
[[ $(hostname -s) == korea-1 ]] || { echo 'korea-1에서 실행하세요.' >&2; exit 1; }
mountpoint -q /NFS_DATA3 || { echo 'NAS3가 마운트되어 있지 않습니다.' >&2; exit 1; }
[[ $(findmnt -n -o FSTYPE -T /NFS_DATA3) == nfs* ]] || { echo 'NAS3의 NFS 마운트를 확인하세요.' >&2; exit 1; }
MFM_SOURCE=/NFS_DATA3/mfm_data/_transfer_lists/261126_autopull
MFM_RX=/NFS_DATA3/mfm_data/_transfer_lists/mondrian_261218
MFM_DEST=/NFS_DATA3/mfm_data/_mondrian_trial10/final_pileup
export PYTHONDONTWRITEBYTECODE=1
[[ -w /NFS_DATA3/mfm_data && -r "$HOME/.ssh/mondrian_207" ]]
mkdir -p "$MFM_RX" "$MFM_DEST"
exec 9>"$MFM_RX/start.lock"
flock -n 9 || { echo '다른 시작 작업이 실행 중입니다.' >&2; exit 1; }
if pgrep -af '[m]ondrian_261218/pull_completed.py'; then
    echo '기존 몬드리안 수신기를 유지합니다.'
    exit 0
fi
# 같은 목적지를 사용하는 다른 이름의 수신기도 잠금으로 확인한다.
python3 -c 'import fcntl,sys; f=open(sys.argv[1],"a+"); fcntl.flock(f,fcntl.LOCK_EX|fcntl.LOCK_NB)' "$MFM_DEST/.nas_pull.lock"
for MFM_FILE in pull_completed.py nas_verification.py; do
    [[ -r "$MFM_SOURCE/$MFM_FILE" ]] || { echo "필요 도구 없음: $MFM_SOURCE/$MFM_FILE" >&2; exit 1; }
done
MFM_HELP=$(python3 "$MFM_SOURCE/pull_completed.py" --help)
[[ $MFM_HELP == *--additional-source-config* && $MFM_HELP == *--receive-jobs* && $MFM_HELP == *rsync_copy_v1* ]] || { echo '수신 도구가 다중 배치·병렬·복사확인 옵션을 지원하지 않습니다.' >&2; exit 1; }
ssh -n -p 22 -i "$HOME/.ssh/mondrian_207" \
  -o IdentitiesOnly=yes -o BatchMode=yes -o ConnectTimeout=15 \
  ubuntu@188.241.6.18 \
  'test -x /data/mfm/software/miniforge3/envs/jj_mfm/bin/python && test -r /data/mfm/runs/trial10_workers/state/cloud_azure_main_subset_03f51118199a/effective_config.json && test -r /data/mfm/runs/trial10_control/state/cloud_azure_main_NA12336/effective_config.json && command -v rsync >/dev/null'
for MFM_FILE in pull_completed.py nas_verification.py; do
    if [[ -e "$MFM_RX/$MFM_FILE" ]]; then
        cmp -s "$MFM_SOURCE/$MFM_FILE" "$MFM_RX/$MFM_FILE" || { echo "기존 시험 도구와 다릅니다. 덮어쓰지 않습니다: $MFM_FILE" >&2; exit 1; }
    else
        cp -p "$MFM_SOURCE/$MFM_FILE" "$MFM_RX/$MFM_FILE"
    fi
done
nohup python3 -u "$MFM_RX/pull_completed.py" \
  --source ubuntu@188.241.6.18 --port 22 \
  --identity "$HOME/.ssh/mondrian_207" \
  --source-code /data/mfm/code/mfm_cloud_preprocess \
  --source-python /data/mfm/software/miniforge3/envs/jj_mfm/bin/python \
  --source-config /data/mfm/runs/trial10_workers/state/cloud_azure_main_subset_03f51118199a/effective_config.json \
  --additional-source-config /data/mfm/runs/trial10_control/state/cloud_azure_main_NA12336/effective_config.json \
  --destination "$MFM_DEST" \
  --batch-size 10 --receive-jobs 10 --watch --poll-interval 60 \
  --verification rsync_copy_v1 --remove-source \
  >> "$MFM_RX/pull.log" 2>&1 < /dev/null 9>&- &
MFM_PID=$!
printf '%s\n' "$MFM_PID" > "$MFM_RX/receiver.pid"
sleep 2
if ! kill -0 "$MFM_PID" 2>/dev/null; then
    tail -n 30 "$MFM_RX/pull.log"
    exit 1
fi
printf '수신기 시작 요청 PID: %s\n' "$MFM_PID"
tail -n 20 "$MFM_RX/pull.log"
